//! Optional dRNA rescue using paired observed ends. The panel supplies structural
//! evidence only. No model or read, including a fragment, is copied from a peer.
use super::{
    decision, gene_id, writer, Args, Assignment, Catalog, Chain, Gap, Locus, Scan, Transcript,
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
const HEADER: &str = "gene\tchain\tfive\tthree\texact_reads";
const MIN_PEERS: usize = 2;
const MIN_MOLECULES: usize = 2;
const END_WINDOW: u32 = 50;
const MIN_DEPTH: usize = 5;
type Peaks = Vec<(u32, u32, usize)>;

pub(crate) fn end_manifests(args: &Args, own: &Value) -> Result<Vec<String>> {
    let mut ids = HashSet::new();
    ids.insert(own["bam"].clone());
    let mut hashes = Vec::new();
    ensure!(
        args.confirm_chain_ends.len() >= MIN_PEERS,
        "at least two independent library directories are required"
    );
    for dir in &args.confirm_chain_ends {
        let f = dir.join("run.json");
        let run: Value = serde_json::from_reader(File::open(&f)?)?;
        let r = &run["request"];
        ensure!(
            r["bam"].is_string() && ids.insert(r["bam"].clone()),
            "repeated BAM in endpoint panel"
        );
        ensure!(
            r["chain_ends"] == "accepted_exact_tail_mapq30_v1"
                && r.get("confirm_chain_ends").is_none()
                && r.get("replicate_evidence").is_none(),
            "endpoint peers must be first-pass --write-chain-ends runs"
        );
        for k in [
            "binary",
            "mode",
            "genome",
            "index",
            "reference",
            "preset",
            "library_type",
            "rescue",
            "terminal",
            "reject_deletion",
            "min_local_percent",
            "skip_invalid",
            "allow_low_depth",
            "multi_anchor",
            "reassign_dropped",
            "reassign_policy",
        ] {
            ensure!(r[k] == own[k], "incompatible endpoint panel {k} in {dir:?}");
        }
        ensure!(
            run["files"]["chain_ends.tsv"] == sha256_file(&dir.join("chain_ends.tsv"))?,
            "corrupt endpoint table in {dir:?}"
        );
        hashes.push(sha256_file(&f)?);
    }
    hashes.sort();
    Ok(hashes)
}

// Only export molecules with exact native and retained chain, a high-quality
// alignment and an A-rich 3' clip. Keep five and three on the SAME read.
pub(super) fn export(
    dir: &Path,
    scan: &Scan,
    models: &[Transcript],
    keys: &[Chain],
    slots: &[Assignment],
    states: &BTreeMap<Chain, &'static str>,
) -> Result<()> {
    let mut out = writer(dir, "chain_ends.tsv")?;
    writeln!(out, "{HEADER}")?;
    for (k, reason) in states {
        if *reason != "accepted" || k.1.len() < 2 {
            continue;
        }
        let v = &scan.all[k];
        if v.reads.len() < MIN_DEPTH || !v.novel.is_empty() {
            continue;
        }
        let mut ends = BTreeMap::new();
        for &(x, y, _, slot) in &v.reads {
            let Some(i) = slot else { continue };
            let s = &slots[i];
            if !scan.tail_slots.contains(&i) || s.new != Some(s.old) || keys[s.old] != *k {
                continue;
            }
            let g = gene_id(&models[s.old]);
            if g == "none" || g.contains("||") {
                continue;
            }
            *ends.entry((g, x, y)).or_insert(0usize) += 1;
        }
        let key = k.text();
        for ((gene, x, y), n) in ends {
            writeln!(out, "{gene}\t{key}\t{x}\t{y}\t{n}")?;
        }
    }
    out.flush()?;
    Ok(())
}

fn supported(peaks: &[Peaks], x: u32, y: u32) -> (usize, usize) {
    let mut peers = 0;
    let mut total = 0;
    for lib in peaks {
        let n: usize = lib
            .iter()
            .filter(|(p, q, _)| p.abs_diff(x) <= END_WINDOW && q.abs_diff(y) <= END_WINDOW)
            .map(|(_, _, n)| *n)
            .sum();
        if n >= MIN_MOLECULES {
            peers += 1;
            total += n;
        }
    }
    (peers, total)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn confirm(
    a: &Args,
    dir: &Path,
    known: &Catalog,
    scan: &Scan,
    models: &[Transcript],
    keys: &[Chain],
    slots: &mut [Assignment],
    kept: &mut [bool],
    states: &mut BTreeMap<Chain, &'static str>,
) -> Result<()> {
    let mut out = writer(dir, "end_confirmations.tsv")?;
    writeln!(
        out,
        "read_id\tmodel_id\tgene\tchain\tfive\tthree\tmatching_libraries\tmatching_reads"
    )?;
    // No new splice gap or model. The existing low-depth, sequence, deletion,
    // clipping, local fraction, endpoint coherence and near-shift vetoes apply.
    let mut low = a.clone();
    low.allow_low_depth = true;
    let mut candidates = HashMap::<(&Locus, Gap), Vec<usize>>::new();
    let mut active = HashSet::new();
    let mut initial = HashMap::new();
    for s in slots.iter() {
        if let Some(i) = s.new {
            active.insert(i);
        }
        initial
            .entry(&keys[s.old])
            .or_insert_with(HashSet::new)
            .insert(s.old);
    }
    for (k, indices) in initial {
        if indices.len() != 1 || k.1.len() < 2 || states.get(k) != Some(&"depth") {
            continue;
        }
        let i = *indices.iter().next().unwrap();
        let g = gene_id(&models[i]);
        if kept[i] || g == "none" || g.contains("||") {
            continue;
        }
        let v = &scan.all[k];
        if !v.novel.is_empty() || decision(k, v, scan, &low) != "low_depth" {
            continue;
        }
        candidates.entry((&k.0, k.1[0])).or_default().push(i);
    }
    // A strict subchain could be an ordinary truncated read. Freeze the set
    // of locally expressed or reference parents before restoring any candidate.
    for parent in known.known.iter().chain(active.iter().map(|&i| &keys[i])) {
        for (p, &gap) in parent.1.iter().enumerate() {
            if let Some(v) = candidates.get_mut(&(&parent.0, gap)) {
                v.retain(|&i| {
                    !(parent.1.len() > keys[i].1.len() && parent.1[p..].starts_with(&keys[i].1))
                });
            }
        }
    }
    let mut rows = Vec::new();
    let mut panel = HashMap::new();
    for i in candidates.into_values().flatten() {
        let k = &keys[i];
        let key = format!("{}\t{}", gene_id(&models[i]), k.text());
        panel.insert(key.clone(), vec![Peaks::new(); a.confirm_chain_ends.len()]);
        rows.push((key, i));
    }
    rows.sort_unstable();
    for (j, path) in a.confirm_chain_ends.iter().enumerate() {
        let mut lines = BufReader::new(File::open(path.join("chain_ends.tsv"))?).lines();
        ensure!(
            lines.next().context("empty endpoint table")?? == HEADER,
            "unsupported endpoint format"
        );
        for line in lines {
            let line = line?;
            let mut t = line.rsplitn(4, '\t');
            let n: usize = t.next().context("missing count")?.parse()?;
            let y = t.next().context("missing 3' end")?.parse()?;
            let x = t.next().context("missing 5' end")?.parse()?;
            let key = t.next().context("missing chain")?;
            ensure!(n > 0, "zero endpoint count");
            if let Some(v) = panel.get_mut(key) {
                v[j].push((x, y, n));
            }
        }
    }
    for (key, i) in rows {
        let k = &keys[i];
        for &(x, y, _, slot) in &scan.all[k].reads {
            let Some(idx) = slot else { continue };
            let s = &mut slots[idx];
            if s.old != i || s.new.is_some() || !scan.tail_slots.contains(&idx) {
                continue;
            }
            let (peers, n) = supported(&panel[&key], x, y);
            if peers < MIN_PEERS {
                continue;
            }
            s.new = Some(i);
            kept[i] = true;
            states.insert(k.clone(), "end_confirmed");
            writeln!(
                out,
                "{}\t{}\t{key}\t{x}\t{y}\t{peers}\t{n}",
                s.read, models[i].name
            )?;
        }
    }
    out.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pairing_is_per_molecule_and_per_library() {
        assert_eq!(
            supported(
                &[vec![(10, 100, 20)], vec![(10, 200, 3), (100, 100, 3)]],
                10,
                100
            ),
            (1, 20)
        );
        assert_eq!(
            supported(
                &[vec![(100, 150, 1), (10, 60, 1)], vec![(100, 50, 2)]],
                50,
                100
            ),
            (2, 4)
        );
        assert_eq!(
            supported(&[vec![(50, 100, 11)], vec![(50, 100, 1)]], 50, 100),
            (1, 11)
        );
    }
}
