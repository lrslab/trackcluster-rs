//! Optional two-pass confirmation of native models by other biological samples.
//! Freeze the evidence before recovery. A vote is never a read or a count.
use super::{
    assess, gene_id,
    library_report::{extension, offset},
    support, writer, Args, Assignment, Catalog, Chain, LibraryType, Scan, Site, Transcript,
};
use crate::flow::artifact_manifest::sha256_file;
use anyhow::{ensure, Context, Result};
use serde_json::Value;
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::File,
    io::{BufRead, BufReader, Write},
    path::Path,
};

pub(crate) const RECURRENCE_VERSION: &str = "native_exact_mq20_v2";
const HEADER: &str =
    "gene\tchain\tstate\texact\tnative_exact20\tmedian5\tmedian3\tpaired25\tlocal_max";
pub(crate) fn valid_sample_id(id: &str) -> bool {
    !id.is_empty()
        && id.len() <= 200
        && id
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
}

pub(crate) fn recurrence_manifests(args: &Args, own: &Value) -> Result<Vec<String>> {
    let mut ids = HashSet::from([own["recurrence_id"].clone()]);
    let mut bams = HashSet::from([own["bam"].clone()]);
    let mut hashes = Vec::new();
    for dir in &args.recurrence_peer {
        let f = dir.join("run.json");
        let run: Value = serde_json::from_reader(File::open(&f)?)?;
        let req = &run["request"];
        ensure!(
            req["recurrence_id"].as_str().is_some_and(valid_sample_id)
                && ids.insert(req["recurrence_id"].clone()),
            "repeated or invalid recurrence sample"
        );
        ensure!(
            req["bam"].is_string() && bams.insert(req["bam"].clone()),
            "repeated recurrence BAM"
        );
        ensure!(
            req["recurrence_export"] == RECURRENCE_VERSION
                && ["recurrence", "confirm_chain_ends", "replicate_evidence"]
                    .iter()
                    .all(|s| req.get(*s).is_none()),
            "recurrence requires first-pass --write-recurrence outputs"
        );
        for key in [
            "binary",
            "mode",
            "genome",
            "index",
            "reference",
            "preset",
            "library_type",
            "reject_deletion",
            "min_local_percent",
            "skip_invalid",
            "multi_anchor",
            "allow_low_depth",
        ] {
            ensure!(
                req[key] == own[key],
                "incompatible recurrence {key} in {dir:?}"
            );
        }
        ensure!(
            run["files"]["recurrence_witnesses.tsv"]
                == sha256_file(&dir.join("recurrence_witnesses.tsv"))?,
            "corrupt recurrence witnesses in {dir:?}"
        );
        hashes.push(sha256_file(&f)?);
    }
    hashes.sort();
    Ok(hashes)
}

#[derive(Debug)]
struct Support {
    state: String,
    n: usize,
    exact20: usize,
    five: u32,
    three: u32,
    paired: usize,
    local_max: usize,
}
pub(super) struct Candidate {
    gene: String,
    proof: Support,
    indices: Vec<usize>,
}

// Do not let an independently repeated truncation count as a new isoform.
// This check only applies to ADDITIONS. No active catalog model is reclassified here.
pub(super) fn collect(
    known: &Catalog,
    scan: &Scan,
    args: &Args,
    states: &BTreeMap<Chain, &'static str>,
    models: &[Transcript],
    keys: &[Chain],
    slots: &[Assignment],
) -> BTreeMap<Chain, Candidate> {
    let mut parents = HashMap::<Site, Vec<&Chain>>::new();
    for m in known.known.iter().chain(states.iter().filter_map(|(k, s)| {
        (*s == "accepted" && scan.all.get(k).is_some_and(|v| v.reads.len() >= 5)).then_some(k)
    })) {
        if m.1.len() >= 3 {
            for &g in &m.1 {
                parents.entry((m.0.clone(), g)).or_default().push(m);
            }
        }
    }
    let mut out = BTreeMap::new();
    for (k, &state) in states {
        if k.1.len() < 2 || !matches!(state, "accepted" | "low_local_fraction" | "depth") {
            continue;
        }
        let Some(v) = scan.all.get(k) else { continue };
        let n = v.reads.len();
        if n < 2 {
            continue;
        }
        let indices: Vec<_> = v
            .reads
            .iter()
            .filter_map(|r| r.3)
            .filter(|&i| &keys[slots[i].old] == k && scan.recurrence_slots.contains(&i))
            .collect();
        if indices.len() < 2 {
            continue;
        }
        let gene = gene_id(&models[slots[indices[0]].old]);
        if gene.is_empty()
            || gene == "."
            || indices
                .iter()
                .any(|&i| gene_id(&models[slots[i].old]) != gene)
        {
            continue;
        }
        // Bypass ONLY depth and percentage. Explicitly retest every downstream veto.
        if state != "accepted" && assess(k, v, scan, args, true) != "accepted" {
            continue;
        }
        // A permissive near-match can pass balanced, but cannot by itself
        // establish a rare recurring junction. Require an exact 5+5 anchor.
        if v.novel.values().any(|anchor| anchor.exact5 == 0) {
            continue;
        }
        let (five, three, _, _) = support(v);
        let paired = v
            .reads
            .iter()
            .filter(|r| r.0.abs_diff(five) <= 25 && r.1.abs_diff(three) <= 25)
            .count();
        if parents
            .get(&(k.0.clone(), k.1[0]))
            .into_iter()
            .flatten()
            .any(|p| offset(k, p).is_some_and(|i| extension(p, i, k.1.len(), (five, three)) < 20))
        {
            continue;
        }
        let local_max =
            k.1.iter()
                .filter_map(|&g| scan.local_max.get(&(k.0.clone(), g)))
                .copied()
                .max()
                .unwrap_or(n);
        let proof = Support {
            state: state.into(),
            n,
            exact20: indices.len(),
            five,
            three,
            paired,
            local_max,
        };
        out.insert(
            k.clone(),
            Candidate {
                gene: gene.to_owned(),
                proof,
                indices,
            },
        );
    }
    out
}

pub(super) fn export(dir: &Path, candidates: &BTreeMap<Chain, Candidate>) -> Result<()> {
    let mut w = writer(dir, "recurrence_witnesses.tsv")?;
    writeln!(w, "{HEADER}")?;
    for (k, c) in candidates {
        let v = &c.proof;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.gene,
            k.text(),
            v.state,
            v.n,
            v.exact20,
            v.five,
            v.three,
            v.paired,
            v.local_max
        )?;
    }
    w.flush()?;
    Ok(())
}

type PeerMap = HashMap<(String, String), Vec<(String, Support)>>;
fn read_panels(args: &Args) -> Result<PeerMap> {
    let mut out = PeerMap::new();
    for path in &args.recurrence_peer {
        let run: Value = serde_json::from_reader(File::open(path.join("run.json"))?)?;
        let id = run["request"]["recurrence_id"]
            .as_str()
            .context("missing recurrence sample")?;
        let mut lines = BufReader::new(File::open(path.join("recurrence_witnesses.tsv"))?).lines();
        ensure!(
            lines.next().context("missing recurrence header")?? == HEADER,
            "invalid recurrence header"
        );
        let mut seen = HashSet::new();
        for line in lines {
            let line = line?;
            let r: Vec<_> = line.split('\t').collect();
            ensure!(
                r.len() == 9 && matches!(r[2], "accepted" | "depth" | "low_local_fraction"),
                "invalid recurrence row"
            );
            let key = (r[0].to_owned(), r[1].to_owned());
            ensure!(seen.insert(key.clone()), "duplicate recurrence row");
            let w = Support {
                state: r[2].into(),
                n: r[3].parse()?,
                exact20: r[4].parse()?,
                five: r[5].parse()?,
                three: r[6].parse()?,
                paired: r[7].parse()?,
                local_max: r[8].parse()?,
            };
            ensure!(
                w.n >= w.exact20 && w.exact20 >= 2 && w.paired <= w.n && w.local_max >= w.n,
                "invalid recurrence counts"
            );
            out.entry(key).or_default().push((id.to_owned(), w));
        }
    }
    for group in out.values_mut() {
        group.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    }
    Ok(out)
}

fn compatible(a: &Support, b: &Support, pcr: bool) -> bool {
    if pcr || a.state == "depth" || b.state == "depth" {
        let bound = if pcr { 25 } else { 50 };
        a.five.abs_diff(b.five) <= bound
            && a.three.abs_diff(b.three) <= 25
            && a.paired * 2 >= a.n
            && b.paired * 2 >= b.n
    } else {
        // The 5' ends of direct RNA can truncate independently.
        a.three.abs_diff(b.three) <= 50
    }
}

fn rule(a: &Support, others: &[(&str, &Support)], depth: bool, pcr: bool) -> Option<&'static str> {
    // PCR copies can recur as a consistent by-product in every technical library.
    // Do not promote a group of individually sub-threshold PCR models.
    let accepted = others
        .iter()
        .any(|(_, w)| w.state == "accepted" && w.n >= 5);
    let independent = !pcr
        && (others.iter().filter(|(_, w)| w.state != "depth").count() >= 2
            || (a.n >= 10 && others.iter().any(|(_, w)| w.state != "depth" && w.n >= 10)));
    if a.state == "low_local_fraction"
        && others
            .iter()
            .filter(|(_, w)| w.state != "depth")
            .map(|(_, w)| w.n)
            .sum::<usize>()
            + a.n
            >= 10
        && (accepted || independent)
    {
        return Some("recurrent_fraction");
    }
    if depth
        && a.state == "depth"
        && (accepted
            || (!pcr
                && others.len() >= 2
                && others.iter().map(|(_, w)| w.n).sum::<usize>() + a.n >= 10))
    {
        return Some("recurrent_depth");
    }
    None
}

pub(super) fn restore(
    args: &Args,
    dir: &Path,
    candidates: &BTreeMap<Chain, Candidate>,
    states: &mut BTreeMap<Chain, &'static str>,
    models: &[Transcript],
    slots: &mut [Assignment],
    kept: &mut [bool],
) -> Result<()> {
    let panel = read_panels(args)?;
    let pcr = args.library_type == Some(LibraryType::PcrCdna);
    let mut log = writer(dir, "recurrence.tsv")?;
    let mut detail = writer(dir, "recurrence_reads.tsv")?;
    writeln!(log,"gene\tchain\tprevious\texact\tnative_exact20\tlocal_max\tmedian5\tmedian3\tpaired25\tpeers\tpeer_exact\tavailable\tdecision\trestored\tpeer_samples")?;
    writeln!(detail, "read_id\tmodel_id\tchain\tdecision")?;
    for (k, c) in candidates {
        let v = &c.proof;
        let phase = states.get_mut(k).context("missing native chain")?;
        if *phase != v.state
            || !(v.state == "low_local_fraction" || (args.recurrence_depth && v.state == "depth"))
        {
            continue;
        }
        let text = k.text();
        let matches: Vec<_> = panel
            .get(&(c.gene.clone(), text.clone()))
            .into_iter()
            .flatten()
            .filter(|(_, w)| compatible(v, w, pcr) && (v.state == "depth" || w.state != "depth"))
            .map(|(s, w)| (s.as_str(), w))
            .collect();
        let free: Vec<_> = c
            .indices
            .iter()
            .copied()
            .filter(|&i| slots[i].new.is_none())
            .collect();
        let mut decision = "insufficient_recurrence";
        let mut added = 0;
        if let Some(code) = rule(v, &matches, args.recurrence_depth, pcr) {
            if free.len() < 2 {
                decision = "already_assigned";
            } else {
                *phase = code;
                decision = code;
                for &idx in &free {
                    let s = &mut slots[idx];
                    ensure!(s.new.is_none() && !s.reassigned, "occupied recurrence slot");
                    s.new = Some(s.old);
                    kept[s.old] = true;
                    writeln!(
                        detail,
                        "{}\t{}\t{}\t{code}",
                        s.read, models[s.old].name, text
                    )?;
                    added += 1;
                }
            }
        }
        let names = matches
            .iter()
            .map(|(s, _)| *s)
            .collect::<Vec<_>>()
            .join(",");
        let total: usize = matches.iter().map(|(_, w)| w.n).sum();
        writeln!(
            log,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{total}\t{}\t{decision}\t{added}\t{names}",
            c.gene,
            text,
            v.state,
            v.n,
            v.exact20,
            v.local_max,
            v.five,
            v.three,
            v.paired,
            matches.len(),
            free.len()
        )?;
    }
    log.flush()?;
    detail.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sample(state: &str, n: usize) -> Support {
        Support {
            state: state.to_string(),
            n,
            exact20: n,
            five: 10,
            three: 300,
            paired: n,
            local_max: 10000,
        }
    }
    #[test]
    fn repeated_pcr_needs_an_independently_accepted_peer() {
        let weak = sample("low_local_fraction", 12);
        let p = sample("low_local_fraction", 15);
        let q = sample("accepted", 5);
        assert_eq!(rule(&weak, &[("a", &p), ("b", &p)], true, true), None);
        assert_eq!(
            rule(&weak, &[("a", &p)], false, false),
            Some("recurrent_fraction")
        );
        assert_eq!(
            rule(&weak, &[("a", &q)], false, true),
            Some("recurrent_fraction")
        );
        let d = sample("depth", 2);
        assert_eq!(rule(&d, &[("a", &p), ("b", &p)], true, true), None);
        assert_eq!(rule(&d, &[("a", &q)], true, true), Some("recurrent_depth"));
        assert_eq!(rule(&d, &[("a", &q)], false, true), None);
    }
    #[test]
    fn distinct_samples_and_endpoints_are_required() {
        let weak = sample("low_local_fraction", 6);
        let mut p = sample("low_local_fraction", 9);
        assert_eq!(rule(&weak, &[("a", &p)], false, false), None);
        assert_eq!(
            rule(&weak, &[("a", &p), ("b", &p)], false, false),
            Some("recurrent_fraction")
        );
        p.three += 50;
        assert!(compatible(&weak, &p, false));
        assert!(!compatible(&weak, &p, true));
        p.three += 1;
        assert!(!compatible(&weak, &p, false));
    }
}
