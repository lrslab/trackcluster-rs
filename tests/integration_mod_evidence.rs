//! Start at clustering with unknown read assignments.
//! A molecule may be counted for expression even when its isoform is unresolved.
mod common;

use std::collections::BTreeMap;
use std::fs;
use std::num::NonZero;
use std::path::Path;
use std::process::{Command, Output};

use common::{assert_success, bed_row, TestDir};
use noodles_bam as bam;
use noodles_sam as sam;
use sam::alignment::io::Write;
use sam::alignment::record::cigar::{op::Kind, Op};
use sam::alignment::record_buf::{Cigar, Sequence};
use sam::header::record::value::{map::ReferenceSequence, Map};
use sha2::{Digest, Sha256};

type Row = BTreeMap<String, String>;
type Exons = &'static [(u32, u32)];
const KEEP: Exons = &[(100, 200), (300, 400), (500, 600)];
const SKIP: Exons = &[(100, 200), (500, 600)];
const TAIL: Exons = &[(520, 600)];
const RETAINED: Exons = &[(100, 600)];

fn table(path: impl AsRef<Path>) -> Vec<Row> {
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .unwrap()
        .deserialize()
        .collect::<Result<_, _>>()
        .unwrap()
}

fn reference(b_gene: &str) -> String {
    bed_row("keep", KEEP, Some("G"), 100) + &bed_row("skip", SKIP, Some(b_gene), 100)
}

struct Fixture {
    dir: TestDir,
    samples: String,
    mods: String,
    sequence: Vec<u8>,
}

impl Fixture {
    fn new(reference: String) -> Self {
        let dir = TestDir::new("mod-evidence");
        fs::write(dir.join("ref.bed"), reference).unwrap();
        let mut sequence = vec![b'T'; 1000];
        sequence[548..553].copy_from_slice(b"GGACT");
        fs::write(
            dir.join("ref.fa"),
            format!(">chr1\n{}\n", std::str::from_utf8(&sequence).unwrap()),
        )
        .unwrap();
        fs::write(dir.join("ref.fa.fai"), "chr1\t1000\t6\t1000\t1001\n").unwrap();
        fs::write(
            dir.join("assay.json"),
            serde_json::json!({
                "schema_version":1, "assay_id":"sim", "caller":"simulated", "caller_version":"1",
                "model_id":"truth", "chemistry":"synthetic", "candidate_rule":"DRACH",
                "source_emission_threshold":null, "source_site_filter":"none",
                "candidate_observations_complete":true, "provenance_status":"user_declared",
                "implicit_skip_policy":"not_applicable", "coordinate_source":"genomic",
                "read_id_mapping":"sample_prefixed", "source_files":[]
            })
            .to_string(),
        )
        .unwrap();
        fs::write(dir.join("compare.tsv"), concat!(
            "contrast_type\tassay_id\tgene\tsite_id\tmod_code\tisoform_a\tisoform_b\tgroup_a\tgroup_b\n",
            "isoform_effect\tsim\tG\tchr1:550:+\tA+a\tkeep\tskip\tNA\tNA\n"
        )).unwrap();
        Self {
            dir,
            samples: "sample\treads\n".into(),
            mods: "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\n".into(),
            sequence,
        }
    }

    // Each tuple specifies a read group, its count, its exons, and the number
    // modified. The last two groups of the mixture differ only in their calls.
    fn sample(&mut self, sample: &str, prefix: &str, groups: &[(usize, Exons, usize)]) {
        let header = sam::Header::builder()
            .add_reference_sequence(
                "chr1",
                Map::<ReferenceSequence>::new(NonZero::new(1000).unwrap()),
            )
            .build();
        let mut writer =
            bam::io::Writer::new(fs::File::create(self.dir.join(format!("{sample}.bam"))).unwrap());
        writer.write_header(&header).unwrap();
        let mut reads = String::new();
        let mut calls = trackcluster_rs::io::mod_calls::OBSERVATION_COLUMNS.join("\t") + "\n";
        for (g, &(count, exons, modified)) in groups.iter().enumerate() {
            let mut cigar = Vec::new();
            let mut sequence = Vec::new();
            for (j, &(a, b)) in exons.iter().enumerate() {
                if j > 0 {
                    cigar.push(Op::new(Kind::Skip, (a - exons[j - 1].1) as usize));
                }
                cigar.push(Op::new(Kind::Match, (b - a) as usize));
                sequence.extend_from_slice(&self.sequence[a as usize..b as usize]);
            }
            for i in 0..count {
                let id = format!("{prefix}g{g}-{i}");
                reads.push_str(&bed_row(&id, exons, None, 0));
                let record = sam::alignment::RecordBuf::builder()
                    .set_name(id.as_str())
                    .set_flags(sam::alignment::record::Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start((exons[0].0 as usize + 1).try_into().unwrap())
                    .set_cigar(cigar.iter().copied().collect::<Cigar>())
                    .set_sequence(Sequence::from(sequence.clone()))
                    .build();
                writer.write_alignment_record(&header, &record).unwrap();
                let probability = if i < modified { "0.9" } else { "0.1" };
                calls.push_str(&format!("sim\t{sample}\t{sample}::{id}\tchr1\t550\t+\tA+a\t{probability}\texplicit_probability\tDRACH\tNA\tNA\n"));
            }
        }
        writer.try_finish().unwrap();
        fs::write(self.dir.join(format!("{sample}.bed")), reads).unwrap();
        fs::write(self.dir.join(format!("{sample}.tsv")), calls).unwrap();
        self.samples.push_str(&format!("{sample}\t{sample}.bed\n"));
        self.mods.push_str(&format!(
            "{sample}\tsim\t{sample}.tsv\tassay.json\t{sample}.bam\n"
        ));
        fs::write(self.dir.join("samples.tsv"), &self.samples).unwrap();
        fs::write(self.dir.join("mods.tsv"), &self.mods).unwrap();
    }

    fn flow(&self, mode: &str, out: &str, extra: &[&str]) -> Vec<Row> {
        let output = self.run_flow(mode, out, extra);
        assert_success(&output, mode);
        table(self.dir.join(out).join("s.isoform_mod_sites.tsv"))
    }

    fn run_flow(&self, mode: &str, out: &str, extra: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .current_dir(self.dir.path())
            .args([
                mode,
                "--reference",
                "ref.bed",
                "--manifest",
                "samples.tsv",
                "--output-root",
                out,
                "--prefix",
                "s",
                "--mod-manifest",
                "mods.tsv",
                "--mod-reference-fasta",
                "ref.fa",
                "--mod-analysis-threshold",
                "sim=0.5",
                "--mod-eligibility-profile",
                "strict",
                "--heartbeat-seconds",
                "0",
            ])
            .args(extra)
            .output()
            .unwrap()
    }

    fn standalone(&self, mapping: &str, extra: &[&str]) -> Output {
        self.aggregate(mapping, "strict", extra)
    }

    fn aggregate(&self, mapping: &str, profile: &str, extra: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .current_dir(self.dir.path())
            .args([
                "mod-aggregate",
                "--manifest",
                "samples.tsv",
                "--isoforms",
                "out/s_isoform.bed",
                "--read-to-isoform",
                mapping,
                "--mod-manifest",
                "mods.tsv",
                "--reference-fasta",
                "ref.fa",
                "--analysis-threshold",
                "sim=0.5",
                "--eligibility-profile",
                profile,
                "--out",
                "standalone",
            ])
            .args(extra)
            .output()
            .unwrap()
    }
}

fn site<'a>(rows: &'a [Row], sample: &str, isoform: &str) -> &'a Row {
    rows.iter()
        .find(|row| row["sample"] == sample && row["isoform_id"] == isoform)
        .unwrap()
}

#[test]
fn expression_shares_tails_but_site_counts_intervals_and_contrasts_do_not() {
    for (prefix, mode) in [("a", "flow"), ("renamed-", "flow-gene")] {
        let mut data = Fixture::new(reference("G"));
        data.sample(
            "S",
            prefix,
            &[(20, KEEP, 20), (20, SKIP, 0), (80, TAIL, 80), (80, TAIL, 0)],
        );
        let rows = data.flow(mode, "out", &["--mod-contrasts", "compare.tsv"]);
        let out = data.dir.join("out");
        let counts = table(out.join("s.isoform_counts.matrix.tsv"));
        assert!(counts.iter().all(|row| row["S"] == "100"));
        let evidence = table(out.join("s_assignment_evidence.tsv"));
        assert_eq!(evidence.len(), 200);
        assert_eq!(
            evidence
                .iter()
                .filter(|row| row["other_best_isoforms"] != "[]")
                .count(),
            160
        );
        let qc = &table(out.join("s.mod_join_qc.tsv"))[0];
        assert_eq!(qc["assigned_reads"], "200");
        assert_eq!(qc["joined_reads"], "200");
        assert_eq!(qc["retained_reads"], "40");
        assert_eq!(qc["excluded_shared_reads"], "160");
        let excluded = table(out.join("s.mod_excluded_reads.tsv"));
        assert_eq!(excluded.len(), 160);
        assert!(excluded.iter().all(|row| row["reason"] == "shared"
            && (row["read_id"].contains("g2-") || row["read_id"].contains("g3-"))));
        for (isoform, positive, fraction) in [("keep", "20", "1"), ("skip", "0", "0")] {
            let row = site(&rows, "S", isoform);
            for key in ["n_assigned", "n_covering", "n_candidate", "n_callable"] {
                assert_eq!(row[key], "20", "{key}");
            }
            for key in [
                "n_excluded_assigned",
                "n_excluded_covering",
                "n_excluded_candidate",
                "n_excluded_callable",
                "n_shared_callable",
            ] {
                assert_eq!(row[key], "80", "{key}");
            }
            assert_eq!(row["n_modified"], positive);
            assert_eq!(row["mod_fraction"], fraction);
            assert_eq!(row["eligibility_reason"], "ok");
            assert_eq!(row["assignment_basis"], "flow_bam");
            // Every ambiguous tail could have come from either model, even
            // though expression allocates just half the tails to each.
            for key in ["n_tied_covering", "n_tied_candidate", "n_tied_callable"] {
                assert_eq!(row[key], "160", "{key}");
            }
            assert_eq!(row["n_tied_modified"], "80");
            let (low, high) = if isoform == "keep" {
                ("0.2", "1")
            } else {
                ("0", "0.8")
            };
            assert_eq!(row["sensitivity_low"], low);
            assert_eq!(row["sensitivity_high"], high);
            let all_modified = row["n_excluded_modified"].parse::<u64>().unwrap()
                + positive.parse::<u64>().unwrap();
            assert_eq!(
                row["all_assigned_mod_fraction"].parse::<f64>().unwrap(),
                all_modified as f64 / 100.
            );
        }
        let keep = site(&rows, "S", "keep");
        assert!(keep["ci_low"].parse::<f64>().unwrap() < 0.85);
        assert!((keep["mean_probability"].parse::<f64>().unwrap() - 0.9).abs() < 1e-12);
        let effects = table(out.join("s.isoform_mod_contrasts.tsv"));
        assert_eq!(effects[0]["delta_fraction"], "1");
        assert_eq!(effects[0]["n_eligible_samples"], "1");
        let pointer: serde_json::Value =
            serde_json::from_slice(&fs::read(out.join("s.mod.current.json")).unwrap()).unwrap();
        let manifest: serde_json::Value = serde_json::from_slice(
            &fs::read(
                out.join("s.mod.generations")
                    .join(pointer["run_id"].as_str().unwrap())
                    .join("manifest.json"),
            )
            .unwrap(),
        )
        .unwrap();
        assert!(manifest["options"]["assignment_policy"].is_string());
        let digest = Sha256::digest(fs::read(out.join("s_assignment_evidence.tsv")).unwrap());
        assert!(manifest["inputs"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v["role"] == "assignment_evidence"
                && v["sha256"] == format!("sha256:{digest:x}")));
        let mapping = "out/s_read_to_isoform.unique.tsv";
        assert_success(&data.standalone(mapping, &[]), "automatic companion");
        assert_eq!(
            table(data.dir.join("standalone.isoform_mod_sites.tsv")),
            rows
        );
        fs::copy(data.dir.join(mapping), data.dir.join("external.tsv")).unwrap();
        assert_success(&data.standalone("external.tsv", &[]), "recheck from BAM");
        let external = table(data.dir.join("standalone.isoform_mod_sites.tsv"));
        assert!(external
            .iter()
            .all(|r| r["assignment_basis"] == "bam_rechecked" && r["n_callable"] == "20"));
        assert_eq!(site(&external, "S", "keep")["mod_fraction"], "1");
        assert_eq!(site(&external, "S", "skip")["mod_fraction"], "0");
        for row in &external {
            let primary = site(&rows, "S", &row["isoform_id"]);
            for key in [
                "n_tied_covering",
                "n_tied_modified",
                "sensitivity_low",
                "sensitivity_high",
            ] {
                assert_eq!(row[key], primary[key], "{key}");
            }
        }
        assert_eq!(
            table(data.dir.join("standalone.mod_excluded_reads.tsv")),
            excluded
        );
    }
}

#[test]
fn renaming_mixed_molecules_cannot_create_an_effect_under_equal_truth() {
    for prefix in ["a", "b"] {
        let mut data = Fixture::new(reference("G"));
        data.sample(
            "S",
            prefix,
            &[
                (20, KEEP, 10),
                (20, SKIP, 10),
                (80, TAIL, 80),
                (80, TAIL, 0),
            ],
        );
        let rows = data.flow("flow", "out", &["--mod-contrasts", "compare.tsv"]);
        assert!(rows.iter().all(|r| r["n_modified"] == "10"
            && r["n_callable"] == "20"
            && r["mod_fraction"] == "0.5"));
        let contrast = &table(data.dir.join("out/s.isoform_mod_contrasts.tsv"))[0];
        assert_eq!(contrast["delta_fraction"], "0");
        fs::copy(
            data.dir.join("out/s_read_to_isoform.unique.tsv"),
            data.dir.join("bare.tsv"),
        )
        .unwrap();
        assert_success(
            &data.aggregate("bare.tsv", "exploratory", &[]),
            "recheck a bare mapping",
        );
        let external = table(data.dir.join("standalone.isoform_mod_sites.tsv"));
        assert!(external
            .iter()
            .all(|r| r["assignment_basis"] == "bam_rechecked"
                && r["n_shared_callable"] == "80"
                && r["mod_fraction"] == "0.5"));
    }
}

#[test]
fn adding_a_sample_expressing_only_the_other_isoform_cannot_move_molecules() {
    let mut data = Fixture::new(reference("G"));
    data.sample("S1", "", &[(20, KEEP, 20), (80, TAIL, 80)]);
    let single = data.flow("flow", "single", &[]);
    data.sample("S2", "", &[(20, SKIP, 0), (80, TAIL, 0)]);
    let joint = data.flow("flow", "joint", &["--mod-contrasts", "compare.tsv"]);
    let only_s1 = joint
        .iter()
        .filter(|r| r["sample"] == "S1")
        .cloned()
        .collect::<Vec<_>>();
    assert_eq!(only_s1, single);
    let out = data.dir.join("joint");
    let matrix = table(out.join("s.isoform_counts.matrix.tsv"));
    assert_eq!(matrix[0]["S1"], "100");
    assert_eq!(matrix[0]["S2"], "0");
    assert_eq!(matrix[1]["S1"], "0");
    assert_eq!(matrix[1]["S2"], "100");
    let effects = table(out.join("s.isoform_mod_contrasts.tsv"));
    assert_eq!(effects[0]["n_eligible_samples"], "0");
    assert_eq!(effects[0]["delta_fraction"], "NA");
    let absent = site(&joint, "S1", "skip");
    assert_eq!(absent["n_excluded_covering"], "0");
    assert_eq!(absent["n_tied_covering"], "80");
    assert_eq!(absent["eligibility_reason"], "unresolved_assignment");
    assert_eq!(absent["sensitivity_low"], "NA");
    let mapping = fs::read_to_string(out.join("s_read_to_isoform.unique.tsv")).unwrap();
    assert!(mapping.lines().all(
        |line| (line.starts_with("S1::") && line.ends_with("\tkeep"))
            || (line.starts_with("S2::") && line.ends_with("\tskip"))
    ));
}

#[test]
fn one_base_into_an_intron_is_not_retention_evidence() {
    let reference =
        bed_row("skip", SKIP, Some("G"), 100) + &bed_row("retained", RETAINED, Some("G"), 100);
    let mut data = Fixture::new(reference);
    data.sample("S", "", &[(20, SKIP, 20), (20, &[(499, 600)], 0)]);
    let rows = data.flow("flow", "out", &[]);
    let retained = site(&rows, "S", "retained");
    assert_eq!(retained["n_weak_structure_callable"], "20");
    assert_eq!(retained["n_callable"], "0");
    assert_eq!(retained["mod_fraction"], "NA");
    assert_eq!(retained["eligibility_reason"], "unresolved_assignment");
    let excluded = table(data.dir.join("out/s.mod_excluded_reads.tsv"));
    assert_eq!(excluded.len(), 20);
    assert!(excluded.iter().all(|row| row["reason"] == "weak_structure"));
    assert_eq!(site(&rows, "S", "skip")["mod_fraction"], "1");
    let summary = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .current_dir(data.dir.path())
        .args([
            "mod-site-summary",
            "--sites",
            "out/s.isoform_mod_sites.tsv",
            "--out",
            "summary",
        ])
        .output()
        .unwrap();
    assert_success(&summary, "summarize structure exclusions");
    let summary = &table(data.dir.join("summary.mod_site_summary.tsv"))[0];
    assert_eq!(summary["summary_state"], "single_eligible");
    assert_eq!(summary["n_isoforms_unresolved_assignment"], "1");
    assert_eq!(summary["n_isoforms_other_ineligible"], "0");
    let mut control = Fixture::new(
        bed_row("skip", SKIP, Some("G"), 100) + &bed_row("retained", RETAINED, Some("G"), 100),
    );
    control.sample("S", "", &[(20, SKIP, 20), (20, RETAINED, 0)]);
    let rows = control.flow("flow", "out", &[]);
    assert_eq!(site(&rows, "S", "retained")["mod_fraction"], "0");
    assert_eq!(site(&rows, "S", "retained")["eligibility_reason"], "ok");
}

#[test]
fn paired_junctions_precede_gene_name_and_gene_ties_stay_out_of_measurements() {
    for other in ["A", "Z"] {
        let mut data = Fixture::new(reference(other));
        data.sample("S", "", &[(20, KEEP, 20), (20, SKIP, 0), (40, TAIL, 20)]);
        let rows = data.flow("flow", "out", &[]);
        assert_eq!(rows.len(), 2);
        for (id, gene, fraction) in [("keep", "G", "1"), ("skip", other, "0")] {
            let row = site(&rows, "S", id);
            assert_eq!(row["gene"], gene);
            assert_eq!(row["n_callable"], "20");
            assert_eq!(row["mod_fraction"], fraction);
            assert_eq!(
                row["n_gene_tie_callable"],
                if gene == other.min("G") { "40" } else { "0" }
            );
        }
        assert_eq!(table(data.dir.join("out/s_gene_id_ties.tsv")).len(), 40);
        let replay = data.flow("flow", "out", &["--count-only"]);
        assert_eq!(rows, replay);
        let ties = data.dir.join("out/s_gene_id_ties.tsv");
        fs::write(ties, "read_id\tgene\tother_tied_genes\n").unwrap();
        let recount = data.run_flow("flow", "out", &["--count-only"]);
        assert!(!recount.status.success());
        let err = String::from_utf8_lossy(&recount.stderr);
        assert!(
            err.contains("gene ties") && err.contains("fail hash validation"),
            "{err}"
        );
        assert!(data.dir.join("out/s.mod.current.json").is_file());
    }
}

#[test]
fn bare_mapping_is_rechecked_and_abutting_blocks_preserve_motif_context() {
    let mut data = Fixture::new(reference("G"));
    data.sample("S", "", &[(20, KEEP, 20), (20, SKIP, 0)]);
    let baseline = data.flow("flow", "out", &[]);
    let catalog = data.dir.join("out/s_isoform.bed");
    let abutting = bed_row(
        "keep",
        &[(100, 200), (300, 400), (500, 550), (550, 600)],
        Some("G"),
        100,
    ) + &bed_row("skip", SKIP, Some("G"), 100);
    fs::write(&catalog, abutting).unwrap();
    fs::copy(
        data.dir.join("out/s_read_to_isoform.unique.tsv"),
        data.dir.join("external.tsv"),
    )
    .unwrap();
    assert_success(&data.standalone("external.tsv", &[]), "abutting blocks");
    let rows = table(data.dir.join("standalone.isoform_mod_sites.tsv"));
    for id in ["keep", "skip"] {
        let row = site(&rows, "S", id);
        assert_eq!(row["site_state"], "present");
        assert_eq!(row["eligibility_reason"], "ok");
        assert_eq!(
            row["mod_fraction"],
            site(&baseline, "S", id)["mod_fraction"]
        );
    }
}

#[test]
fn legacy_shared_list_is_used_but_cannot_replace_recorded_evidence() {
    let mut data = Fixture::new(reference("G"));
    data.sample("S", "", &[(20, KEEP, 20), (20, SKIP, 0), (40, TAIL, 20)]);
    data.flow("flow", "out", &[]);
    let current = "out/s_read_to_isoform.unique.tsv";
    let legacy = "legacy_read_to_isoform.unique.tsv";
    let shared = "legacy_shared_reads.tsv";
    fs::copy(data.dir.join(current), data.dir.join(legacy)).unwrap();
    fs::copy(
        data.dir.join("out/s_shared_reads.tsv"),
        data.dir.join(shared),
    )
    .unwrap();
    for extra in [&[][..], &["--shared-reads", shared]] {
        assert_success(&data.standalone(legacy, extra), "legacy shared list");
        let rows = table(data.dir.join("standalone.isoform_mod_sites.tsv"));
        assert_eq!(rows.len(), 2);
        assert!(rows
            .iter()
            .all(|r| r["assignment_basis"] == "shared_list_bam"
                && r["n_callable"] == "20"
                && r["n_shared_callable"] == "20"));
        assert_eq!(site(&rows, "S", "keep")["mod_fraction"], "1");
        assert_eq!(site(&rows, "S", "skip")["mod_fraction"], "0");
        assert!(rows
            .iter()
            .all(|r| r["n_tied_candidate"] == "NA" && r["sensitivity_high"] == "NA"));
    }
    let mismatch = data.standalone(current, &["--shared-reads", shared]);
    assert!(!mismatch.status.success());
    assert!(String::from_utf8_lossy(&mismatch.stderr).contains("fails hash validation"));
    fs::remove_file(data.dir.join("out/s_assignment_evidence.tsv")).unwrap();
    let missing = data.standalone(current, &[]);
    assert!(!missing.status.success());
    assert!(String::from_utf8_lossy(&missing.stderr).contains("read recorded assignment evidence"));
}

#[test]
fn stale_or_incomplete_assignment_evidence_is_rejected_before_publishing() {
    let mut data = Fixture::new(reference("G"));
    data.sample("S", "", &[(20, KEEP, 20), (20, SKIP, 0), (40, TAIL, 20)]);
    data.flow("flow", "out", &[]);
    let path = data.dir.join("out/s_assignment_evidence.tsv");
    let raw = fs::read_to_string(&path).unwrap();
    let mut lines = raw.lines();
    let header = lines.next().unwrap();
    let first = lines.next().unwrap();
    let external = "external.tsv";
    fs::copy(
        data.dir.join("out/s_read_to_isoform.unique.tsv"),
        data.dir.join(external),
    )
    .unwrap();
    let run = || {
        data.standalone(
            external,
            &["--assignment-evidence", "out/s_assignment_evidence.tsv"],
        )
    };
    assert_success(&run(), "explicit companion");
    let previous = fs::read(data.dir.join("standalone.isoform_mod_sites.tsv")).unwrap();
    for (bad, expected) in [
        (
            format!("{header}\n{first}\n"),
            "incomplete assignment evidence",
        ),
        (format!("{raw}{first}\n"), "duplicate assignment evidence"),
        (raw.replacen("\tkeep\t", "\tskip\t", 1), "expected \"keep\""),
        (
            raw.replacen("\t[]\t", "\t[\"absent\"]\t", 1),
            "invalid alternative",
        ),
        (
            raw.replacen("\tfalse\t", "\tmaybe\t", 1),
            "invalid gene_id_tie",
        ),
        (
            raw.replacen("[100,200]", "[200,100]", 1),
            "invalid aligned exon order",
        ),
    ] {
        fs::write(&path, bad).unwrap();
        let output = run();
        assert!(!output.status.success(), "{expected}");
        let error = String::from_utf8_lossy(&output.stderr);
        assert!(error.contains(expected), "{error}");
        assert_eq!(
            fs::read(data.dir.join("standalone.isoform_mod_sites.tsv")).unwrap(),
            previous
        );
    }
    let summary = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .current_dir(data.dir.path())
        .args([
            "mod-site-summary",
            "--sites",
            "out/s.isoform_mod_sites.tsv",
            "--out",
            "summary",
        ])
        .output()
        .unwrap();
    assert!(!summary.status.success());
    assert!(String::from_utf8_lossy(&summary.stderr)
        .contains("assignment_evidence input failed hash validation"));
}

#[test]
fn unknown_excluded_calls_do_not_invalidate_the_retained_denominator() {
    let mut data = Fixture::new(reference("G"));
    data.sample("S", "", &[(20, KEEP, 20), (20, SKIP, 0), (40, TAIL, 20)]);
    let path = data.dir.join("S.tsv");
    let text = fs::read_to_string(&path).unwrap();
    let mut lines: Vec<_> = text.lines().map(str::to_owned).collect();
    for row in &mut lines {
        if row.contains("::g2-") {
            *row = row
                .replace("0.9\texplicit_probability", "NA\tunknown")
                .replace("0.1\texplicit_probability", "NA\tunknown");
        }
    }
    fs::write(path, lines.join("\n") + "\n").unwrap();
    let rows = data.flow("flow", "out", &[]);
    assert_eq!(rows.len(), 2);
    for row in rows {
        assert_eq!(row["eligibility_reason"], "ok");
        assert_eq!(row["n_callable"], "20");
        assert_eq!(row["n_unknown"], "0");
        assert_eq!(row["n_excluded_candidate"], "20");
        assert_eq!(row["n_excluded_callable"], "0");
        assert_eq!(row["all_assigned_mod_fraction"], "NA");
    }
}

#[test]
fn mismatched_structures_or_assignments_cannot_move_calls_to_another_model() {
    let mut data = Fixture::new(reference("G"));
    data.sample("S", "", &[(20, KEEP, 20), (20, SKIP, 0)]);
    data.flow("flow", "out", &[]);
    let mapping = fs::read_to_string(data.dir.join("out/s_read_to_isoform.unique.tsv")).unwrap();
    let evidence = fs::read_to_string(data.dir.join("out/s_assignment_evidence.tsv")).unwrap();
    fs::write(data.dir.join("mapped.tsv"), &mapping).unwrap();
    fs::write(
        data.dir.join("discordant.tsv"),
        evidence.replacen("[100,200]", "[101,200]", 1),
    )
    .unwrap();
    assert_success(
        &data.standalone("mapped.tsv", &["--assignment-evidence", "discordant.tsv"]),
        "disagreeing BAM and BED",
    );
    let rows = table(data.dir.join("standalone.isoform_mod_sites.tsv"));
    let keep = site(&rows, "S", "keep");
    assert_eq!(keep["n_unverified_callable"], "1");
    assert_eq!(keep["n_modified"], "19");
    assert_eq!(keep["eligibility_reason"], "low_covering");

    // Even if a supplied mapping moves a modified read from keep to skip,
    // neither retained model should receive that call on a BAM recheck.
    fs::write(
        data.dir.join("mapped.tsv"),
        mapping.replacen("\tkeep\n", "\tskip\n", 1),
    )
    .unwrap();
    assert_success(
        &data.standalone("mapped.tsv", &[]),
        "disagreeing external assignment",
    );
    let rows = table(data.dir.join("standalone.isoform_mod_sites.tsv"));
    assert_eq!(site(&rows, "S", "keep")["n_modified"], "19");
    let skip = site(&rows, "S", "skip");
    assert_eq!(skip["n_unverified_callable"], "1");
    assert_eq!(skip["n_modified"], "0");
    assert_eq!(skip["n_callable"], "20");
    assert_eq!(skip["mod_fraction"], "0");
}

#[test]
fn opposite_candidate_loss_leaves_equal_truth_inside_both_sensitivity_ranges() {
    let mut data = Fixture::new(reference("G"));
    data.sample("S", "", &[(100, KEEP, 50), (100, SKIP, 50)]);
    let calls = data.dir.join("S.tsv");
    let input = fs::read_to_string(&calls).unwrap();
    let mut output = String::new();
    for line in input.lines() {
        let read = line.split('\t').nth(2).unwrap();
        if let Some((group, ordinal)) = read.split_once('-') {
            let i = ordinal.parse::<usize>().unwrap();
            if (group == "S::g0" && i >= 80) || (group == "S::g1" && i < 20) {
                continue;
            }
        }
        output.push_str(line);
        output.push('\n');
    }
    fs::write(calls, output).unwrap();
    // The fixture provides a single site. Missing a candidate also means
    // missing every observation on that read, so adjust just the global gate.
    let rows = data.flow("flow", "out", &["--mod-min-read-join-rate", "0.8"]);
    for (id, fraction, low, high) in [
        ("keep", "0.625", "0.5", "0.7"),
        ("skip", "0.375", "0.3", "0.5"),
    ] {
        let row = site(&rows, "S", id);
        assert_eq!(row["eligibility"], "eligible");
        assert_eq!(row["n_covering"], "100");
        assert_eq!(row["n_callable"], "80");
        assert_eq!(row["n_tied_covering"], "0");
        assert_eq!(row["mod_fraction"], fraction);
        assert_eq!(row["sensitivity_low"], low);
        assert_eq!(row["sensitivity_high"], high);
    }
    let raw = fs::read_to_string(data.dir.join("out/s.isoform_mod_sites.tsv")).unwrap();
    let tampered = raw.replace("\t0.5\t0.7\n", "\t0.6\t0.7\n");
    assert_ne!(raw, tampered);
    fs::write(data.dir.join("tampered.tsv"), tampered).unwrap();
    let failed = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .current_dir(data.dir.path())
        .args([
            "mod-site-summary",
            "--sites",
            "tampered.tsv",
            "--out",
            "bad",
        ])
        .output()
        .unwrap();
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("sensitivity extremes disagree"));
}

#[test]
fn shared_calls_do_not_hide_missing_observations_in_the_retained_population() {
    let mut data = Fixture::new(reference("G"));
    data.sample("S", "", &[(20, KEEP, 20), (20, SKIP, 0), (160, TAIL, 80)]);
    data.flow("flow", "out", &[]);
    let calls = data.dir.join("S.tsv");
    // All 160 shared reads joined but only 20 of the 40 informative reads did.
    let filtered = fs::read_to_string(&calls)
        .unwrap()
        .lines()
        .filter(|line| !line.contains("::g0-"))
        .collect::<Vec<_>>()
        .join("\n");
    fs::write(calls, filtered + "\n").unwrap();
    let mapping = "out/s_read_to_isoform.unique.tsv";
    let output = data.standalone(mapping, &[]);
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("retained read join rate 0.500000"));
    assert_success(
        &data.standalone(mapping, &["--allow-low-global-join"]),
        "diagnostic join",
    );
    let qc = &table(data.dir.join("standalone.mod_join_qc.tsv"))[0];
    assert_eq!(qc["read_join_rate"], "0.9");
    assert_eq!(qc["retained_read_join_rate"], "0.5");
    let rows = table(data.dir.join("standalone.isoform_mod_sites.tsv"));
    assert!(rows
        .iter()
        .all(|row| row["eligibility_reason"] == "join_rate_low"));
    let keep = site(&rows, "S", "keep");
    assert_eq!(keep["n_covering"], "20");
    assert_eq!(keep["n_callable"], "0");
    assert_eq!(keep["n_not_candidate"], "20");
}
