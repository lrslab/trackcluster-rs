mod common;

use common::TestDir;
use noodles_bam as bam;
use noodles_sam as sam;
use sam::alignment::io::Write as _;
use sam::alignment::record::cigar::{op::Kind, Op};
use sam::alignment::record_buf::{
    data::field::{value::Array, Value},
    Cigar, Data, Sequence,
};
use std::{
    fs,
    process::{Command, Output},
};

const MODEL: &str = "rna004_130bps_sup@v5.2.0_m6A_DRACH@v1";
const CALLER: &str = "@PG\tID:basecaller\tPN:dorado\tVN:1.3.0+6ea400189\tCL:dorado \"basecaller\" \"rna004_130bps_sup@v5.2.0\" reads --modified-bases m6A_DRACH m5C_2OmeC\n";
const ALIGNER: &str = "@PG\tID:aligner\tPP:basecaller\tPN:dorado\tVN:1.0.0+4a76f8aa\tDS:2.28-r1209\n@PG\tID:sort\tPP:aligner\tPN:samtools\tVN:1.17\n";

fn rg(id: &str, model: &str, pg: Option<&str>) -> String {
    format!(
        "@RG\tID:{id}\tDS:basecall_model=rna004_130bps_sup@v5.2.0 modbase_models={model}{}\n",
        pg.map(|p| format!("\tPG:{p}")).unwrap_or_default()
    )
}

fn run(
    header: &str,
    contexts: &[(Option<&str>, Option<&str>)],
    extra: &[&str],
) -> (TestDir, Output) {
    run_fixture(header, contexts, extra, MODEL, "A+a?,0;")
}

fn run_fixture(
    header: &str,
    contexts: &[(Option<&str>, Option<&str>)],
    extra: &[&str],
    model: &str,
    mm: &str,
) -> (TestDir, Output) {
    let root = TestDir::new("dorado-source-provenance");
    let path = root.join("input.bam");
    let header: sam::Header = format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n{header}")
        .parse()
        .unwrap();
    let mut writer = bam::io::Writer::new(fs::File::create(&path).unwrap());
    writer.write_header(&header).unwrap();
    for (i, (rg, pg)) in contexts.iter().enumerate() {
        let mut fields = vec![
            (
                sam::alignment::record::data::field::Tag::BASE_MODIFICATIONS,
                Value::from(mm),
            ),
            (
                sam::alignment::record::data::field::Tag::BASE_MODIFICATION_PROBABILITIES,
                Value::Array(Array::UInt8(if mm == "A+a?;" { vec![] } else { vec![0] })),
            ),
            (
                sam::alignment::record::data::field::Tag::BASE_MODIFICATION_SEQUENCE_LENGTH,
                Value::UInt32(5),
            ),
        ];
        for (tag, value) in [
            (sam::alignment::record::data::field::Tag::READ_GROUP, *rg),
            (sam::alignment::record::data::field::Tag::PROGRAM, *pg),
        ] {
            if let Some(v) = value {
                fields.push((tag, Value::from(v)));
            }
        }
        let data: Data = fields.into_iter().collect();
        let cigar: Cigar = [Op::new(Kind::Match, 5)].into_iter().collect();
        let record = sam::alignment::RecordBuf::builder()
            .set_name(format!("read{i}"))
            .set_flags(sam::alignment::record::Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start("101".parse().unwrap())
            .set_mapping_quality(sam::alignment::record::MappingQuality::new(60).unwrap())
            .set_cigar(cigar)
            .set_sequence(Sequence::from(b"GGACT".to_vec()))
            .set_data(data)
            .build();
        writer.write_alignment_record(&header, &record).unwrap();
    }
    writer.try_finish().unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args([
            "mod-import-dorado",
            "--sample",
            "S1",
            "--assay-id",
            "test",
            "--model-id",
            model,
            "--candidate-rule",
            "DRACH",
        ])
        .arg("--bam")
        .arg(path)
        .arg("--out")
        .arg(root.join("out"))
        .args(extra)
        .output()
        .unwrap();
    (root, output)
}

fn metadata(root: &TestDir, output: &Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_str(&fs::read_to_string(root.join("out.assay.json")).unwrap()).unwrap()
}

fn rejects(root: &TestDir, output: &Output, text: &str) {
    assert!(!output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stderr).contains(text),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(!root.join("out.assay.json").exists());
    assert!(!root.join("out.observations.tsv").exists());
}

#[test]
fn terrence_dorado_chain_recovers_rg_model_and_nonapplicable_threshold() {
    let (root, out) = run(
        &format!("{CALLER}{ALIGNER}{}", rg("rg1", MODEL, None)),
        &[(Some("rg1"), None)],
        &[],
    );
    let m = metadata(&root, &out);
    assert_eq!(m["caller_version"], "1.3.0+6ea400189");
    assert_eq!(m["provenance_status"], "verified_from_pg");
    assert!(m["source_emission_threshold"].is_null());
    assert_eq!(
        m["dorado_provenance"]["emission_policy"],
        "not_applicable_motif"
    );
    assert_eq!(m["dorado_provenance"]["primary_records_checked"], 1);
    assert_eq!(m["dorado_provenance"]["used_read_groups"]["rg1"], 1);
    assert!(fs::read_to_string(root.join("out.observations.tsv"))
        .unwrap()
        .contains("0.001953125\texplicit_probability"));
}

#[test]
fn dorado_basecaller_selectors_are_checked_against_the_resolved_read_group_model() {
    for (selector, compatible) in [
        ("sup@v5.2.0", true),
        ("sup@v5.2", true),
        ("sup@latest", true),
        ("sup", true),
        ("sup@v5.2,m6A_DRACH@v1", true),
        ("/models/rna004_130bps_sup@v5.2.0", true),
        ("hac@v5.2.0", false),
        ("hac", false),
        ("sup@v5.2.1", false),
        ("sup@v5", false),
        ("sup@v5..2", false),
        ("sup@v5.2.0.1", false),
        ("hac@v5.2,m6A_DRACH@v1", false),
        ("rna002_70bps_sup@v5.2.0", false),
        ("/models/sup@v5.2.0", false),
    ] {
        let mut caller = CALLER.replace("rna004_130bps_sup@v5.2.0", selector);
        if selector.contains(',') {
            caller = caller.replace(" --modified-bases m6A_DRACH m5C_2OmeC", "");
        }
        let header = format!("{caller}{ALIGNER}{}", rg("rg", MODEL, None));
        let (root, out) = run(&header, &[(Some("rg"), None)], &[]);
        if compatible {
            assert_eq!(
                metadata(&root, &out)["provenance_status"],
                "verified_from_pg",
                "{selector}"
            );
        } else {
            rejects(&root, &out, "@RG basecall_model conflicts");
        }
    }
}

#[test]
fn inline_modification_codes_and_versions_must_include_the_resolved_model() {
    for (modifications, compatible) in [
        ("m5C_2OmeC@v1", false),
        ("m6A_DRACH@v2", false),
        ("m5C_2OmeC@v1,m6A_DRACH@v1", true),
        ("m6A_DRACH@latest", true),
        ("m6A_DRACH", true),
    ] {
        let caller = CALLER
            .replace(
                "rna004_130bps_sup@v5.2.0",
                &format!("sup@v5.2,{modifications}"),
            )
            .replace(" --modified-bases m6A_DRACH m5C_2OmeC", "");
        let (root, out) = run(
            &format!("{caller}{}", rg("rg", MODEL, None)),
            &[(Some("rg"), None)],
            &[],
        );
        if compatible {
            assert_eq!(
                metadata(&root, &out)["provenance_status"],
                "verified_from_pg"
            );
        } else {
            rejects(&root, &out, "inline modification selector");
        }
    }
}

#[test]
fn options_before_the_simplex_model_cannot_hide_or_create_a_conflict() {
    // UHRR places the device and poly(A) options before the positional model.
    // A model-shaped option value must not be taken for that positional model.
    for (options, selector, compatible) in [
        (
            "--device cuda:0 --recursive --estimate-poly-a",
            "hac@v5.2.0,m6A_DRACH",
            false,
        ),
        (
            "--models-directory /models/hac@v5.2.0 --device=cuda:0",
            "sup@v5.2.0",
            true,
        ),
        (
            "--models-directory /models/sup@v5.2.0 -r",
            "hac@v5.2.0",
            false,
        ),
        (
            "--modified-bases m6A_DRACH m5C_2OmeC --emit-moves",
            "hac@v5.2.0",
            false,
        ),
    ] {
        let caller = CALLER.replace(
            "\"rna004_130bps_sup@v5.2.0\" reads --modified-bases m6A_DRACH m5C_2OmeC",
            &format!("{options} \"{selector}\" reads"),
        );
        let (root, out) = run(
            &format!("{caller}{}", rg("rg", MODEL, None)),
            &[(Some("rg"), None)],
            &[],
        );
        if compatible {
            assert_eq!(
                metadata(&root, &out)["provenance_status"],
                "verified_from_pg"
            );
        } else {
            rejects(&root, &out, "@RG basecall_model conflicts");
        }
    }
}

#[test]
fn every_used_read_group_must_support_the_target_model() {
    let header = format!(
        "{CALLER}{ALIGNER}{}{}",
        rg("good", MODEL, None),
        rg("bad", "rna004_130bps_sup@v5.2.0_m5C_2OmeC@v1", None)
    );
    let (root, out) = run(&header, &[(Some("good"), None)], &[]);
    assert_eq!(
        metadata(&root, &out)["provenance_status"],
        "verified_from_pg"
    );
    let (root, out) = run(&header, &[(Some("good"), None), (Some("bad"), None)], &[]);
    rejects(&root, &out, "conflicts with @RG");
}

#[test]
fn missing_and_unknown_read_groups_never_inherit_an_arbitrary_rg() {
    let header = format!("{CALLER}{ALIGNER}{}", rg("good", MODEL, None));
    let (root, out) = run(&header, &[(None, None)], &[]);
    assert_eq!(metadata(&root, &out)["provenance_status"], "unavailable");
    let (root, out) = run(&header, &[(Some("absent"), None)], &[]);
    rejects(&root, &out, "unknown read group");
}

#[test]
fn ambiguous_callers_require_a_read_or_rg_program_link() {
    let other="@PG\tID:other\tPN:dorado\tVN:0.9.1\tCL:dorado basecaller sup reads --modified-bases-models other-model --modified-bases-threshold 0.05\n";
    let header = format!("{CALLER}{ALIGNER}{other}{}", rg("good", MODEL, None));
    let (root, out) = run(&header, &[(Some("good"), None)], &[]);
    assert_eq!(metadata(&root, &out)["provenance_status"], "unavailable");
    let (root, out) = run(&header, &[(Some("good"), Some("sort"))], &[]);
    assert_eq!(
        metadata(&root, &out)["provenance_status"],
        "verified_from_pg"
    );
    let header = format!(
        "{CALLER}{ALIGNER}{other}{}",
        rg("good", MODEL, Some("sort"))
    );
    let (root, out) = run(&header, &[(Some("good"), None)], &[]);
    assert_eq!(
        metadata(&root, &out)["provenance_status"],
        "verified_from_pg"
    );
    let (root, out) = run(&header, &[(Some("good"), Some("other"))], &[]);
    rejects(&root, &out, "conflicting read and read-group program");
}

#[test]
fn broken_program_chains_fail_closed() {
    for bad in [
        "@PG\tID:bad\tPN:samtools\tPP:missing\n",
        "@PG\tID:bad\tPN:samtools\tPP:bad\n",
    ] {
        let header = format!("{CALLER}{bad}{}", rg("good", MODEL, None));
        let (root, out) = run(&header, &[(Some("good"), Some("bad"))], &[]);
        rejects(&root, &out, "program chain");
    }
}

#[test]
fn unknown_caller_version_cannot_claim_nonapplicable_threshold() {
    let caller = CALLER.replace("1.3.0+6ea400189", "9.9.9");
    let (root, out) = run(
        &format!("{caller}{}", rg("rg", MODEL, None)),
        &[(Some("rg"), None)],
        &[],
    );
    let m = metadata(&root, &out);
    assert_eq!(m["provenance_status"], "unavailable");
    assert_eq!(m["dorado_provenance"]["emission_policy"], "unavailable");
}

#[test]
fn motif_unfiltered_evidence_does_not_allow_unknown_as_unmodified() {
    let header = format!("{CALLER}{}", rg("rg", MODEL, None));
    let (root, out) = run(
        &header,
        &[(Some("rg"), None)],
        &[
            "--source-emission-threshold",
            "0.05",
            "--question-mark-policy",
            "below-emission-threshold",
        ],
    );
    rejects(&root, &out, "not applicable");
}

#[test]
fn provenance_is_not_verified_by_combining_different_pg_records() {
    let header=format!("@PG\tID:with-version\tPN:dorado\tVN:0.9.1\tCL:dorado basecaller sup reads\n@PG\tID:with-model\tPN:dorado\tCL:dorado basecaller sup reads --modified-bases-models {MODEL} --modified-bases-threshold 0.05\n");
    let (root, out) = run(&header, &[(None, Some("with-model"))], &[]);
    let m = metadata(&root, &out);
    assert_eq!(m["caller_version"], "unknown");
    assert_eq!(m["source_emission_threshold"], 0.05);
    assert_eq!(m["provenance_status"], "unavailable");
}

#[test]
fn complete_model_record_is_not_conflicted_by_unrelated_dorado_stage() {
    let header=format!("@PG\tID:caller\tPN:dorado\tVN:0.9.1\tCL:dorado basecaller sup reads --modified-bases-models {MODEL} --modified-bases-threshold 0.05\n@PG\tID:trim\tPN:dorado\tVN:1.2.0\tCL:dorado trim reads\n");
    let (root, out) = run(&header, &[(None, None)], &[]);
    let m = metadata(&root, &out);
    assert_eq!(m["caller_version"], "0.9.1");
    assert_eq!(m["source_emission_threshold"], 0.05);
    assert_eq!(m["provenance_status"], "verified_from_pg");
}

#[test]
fn contradictory_pg_rg_models_and_automatic_selections_are_rejected() {
    for caller in [
        CALLER.replace(
            "--modified-bases m6A_DRACH m5C_2OmeC",
            "--modified-bases m5C_2OmeC",
        ),
        CALLER.replace(
            "--modified-bases m6A_DRACH m5C_2OmeC",
            "--modified-bases-models wrong-model",
        ),
        CALLER.replace("rna004_130bps_sup@v5.2.0", "rna004_130bps_hac@v5.2.0"),
    ] {
        let (root, out) = run(
            &format!("{caller}{}", rg("rg", MODEL, None)),
            &[(Some("rg"), None)],
            &[],
        );
        rejects(&root, &out, "conflicts");
    }
}

#[test]
fn unsupported_model_cannot_gain_a_threshold_exception_from_candidate_rule() {
    let model = "rna004_130bps_sup@v5.2.0_m6A_DRACH@v99";
    let header = format!("{CALLER}{}", rg("rg", model, None));
    let (root, out) = run_fixture(&header, &[(Some("rg"), None)], &[], model, "A+a?,0;");
    let m = metadata(&root, &out);
    assert_eq!(m["provenance_status"], "unavailable");
    assert_eq!(m["dorado_provenance"]["emission_policy"], "unavailable");
}

#[test]
fn explicit_but_irrelevant_motif_threshold_is_recorded_without_becoming_effective() {
    let caller = CALLER.trim_end().to_owned() + " --modified-bases-threshold 0.05\n";
    let (root, out) = run(
        &format!("{caller}{}", rg("rg", MODEL, None)),
        &[(Some("rg"), None)],
        &[],
    );
    let m = metadata(&root, &out);
    assert_eq!(m["provenance_status"], "verified_from_pg");
    assert!(m["source_emission_threshold"].is_null());
    assert_eq!(
        m["dorado_provenance"]["command_thresholds"],
        serde_json::json!([0.05])
    );
}

#[test]
fn malformed_threshold_and_mixed_callers_fail_closed() {
    for value in ["NaN", "", "0.05 --modified-bases-threshold 0.1"] {
        let caller = CALLER.trim_end().to_owned() + " --modified-bases-threshold " + value + "\n";
        let (root, out) = run(
            &format!("{caller}{}", rg("rg", MODEL, None)),
            &[(Some("rg"), None)],
            &[],
        );
        rejects(&root, &out, "--modified-bases-threshold");
    }
    for (version, threshold, expected) in [
        ("1.3.1", "0.05", "conflicting versions"),
        (
            "1.3.0+6ea400189",
            "0.1",
            "conflicting --modified-bases-threshold",
        ),
    ] {
        let first = CALLER.trim_end().to_owned() + " --modified-bases-threshold 0.05\n";
        let second = CALLER
            .replace("ID:basecaller", "ID:second")
            .replace("1.3.0+6ea400189", version)
            .trim_end()
            .to_owned()
            + " --modified-bases-threshold "
            + threshold
            + "\n";
        let header = format!(
            "{first}{second}{}{}",
            rg("one", MODEL, Some("basecaller")),
            rg("two", MODEL, Some("second"))
        );
        let (root, out) = run(&header, &[(Some("one"), None), (Some("two"), None)], &[]);
        rejects(&root, &out, expected);
    }
}

#[test]
fn motif_provenance_does_not_turn_missing_probabilities_into_unmodified_calls() {
    let header = format!("{CALLER}{}", rg("rg", MODEL, None));
    let (root, out) = run_fixture(&header, &[(Some("rg"), None)], &[], MODEL, "A+a?;");
    let m = metadata(&root, &out);
    assert_eq!(m["provenance_status"], "verified_from_pg");
    assert_eq!(m["implicit_skip_policy"], "unknown");
    let obs = fs::read_to_string(root.join("out.observations.tsv")).unwrap();
    assert!(obs.contains("\tNA\tunknown\tDRACH\t"));
    assert!(!obs.contains("\texplicit_probability\t"));
    assert!(!obs.contains("\timplicit_below_emission_threshold\t"));
}

#[test]
fn not_applicable_metadata_requires_supported_semantics_and_cannot_supply_a_threshold() {
    let header = format!("{CALLER}{}", rg("rg", MODEL, None));
    let (root, out) = run(&header, &[(Some("rg"), None)], &[]);
    let original = metadata(&root, &out);
    let typed: trackcluster_rs::modification::AssayMetadata =
        serde_json::from_value(original.clone()).unwrap();
    assert!(typed.validate().is_ok());
    for (field, value) in [
        ("caller_version", serde_json::json!("9.9.9")),
        ("source_emission_threshold", serde_json::json!(0.05)),
        ("implicit_skip_policy", serde_json::json!("low_probability")),
        (
            "candidate_rule",
            serde_json::json!("all-target-canonical-bases"),
        ),
    ] {
        let mut changed = original.clone();
        changed[field] = value;
        let typed: trackcluster_rs::modification::AssayMetadata =
            serde_json::from_value(changed).unwrap();
        assert!(typed.validate().is_err(), "{field}");
    }
    let mut legacy = original;
    legacy.as_object_mut().unwrap().remove("dorado_provenance");
    legacy["provenance_status"] = serde_json::json!("user_declared");
    let typed: trackcluster_rs::modification::AssayMetadata =
        serde_json::from_value(legacy).unwrap();
    assert!(typed.validate().is_ok());
}
