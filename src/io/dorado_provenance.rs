//! Caller/model evidence bound to the primary reads actually imported from a BAM.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::path::Path;
use std::time::SystemTime;

use anyhow::{bail, Context};
use noodles_bam as bam;
use noodles_sam as sam;
use sam::alignment::record::data::field::{Tag, Value};
use sha2::{Digest, Sha256};

use super::modbam::{
    command_tokens, is_dorado_program_identity, option_values, DoradoPgProvenance,
};
use crate::modification::types::dorado_motif_unfiltered_basis;
use crate::modification::{DoradoEmissionPolicy, DoradoProvenanceEvidence, ProvenanceStatus};

pub(crate) struct Request<'a> {
    pub(crate) model_id: &'a str,
    pub(crate) caller_version: &'a str,
    pub(crate) candidate_rule: &'a str,
    pub(crate) mod_code: &'a str,
    pub(crate) chemistry: &'a str,
    pub(crate) source_emission_threshold: Option<f64>,
}

pub(crate) struct ResolvedProvenance {
    pub(crate) caller_version: String,
    pub(crate) source_emission_threshold: Option<f64>,
    pub(crate) status: ProvenanceStatus,
    pub(crate) evidence: DoradoProvenanceEvidence,
    pub(crate) summary: DoradoPgProvenance,
    pub(crate) input_len: u64,
    pub(crate) input_modified: Option<SystemTime>,
}

type Fields = BTreeMap<String, String>;
type ReadContexts = BTreeMap<(Option<String>, Option<String>), u64>;

fn model_matches(declared: &str, recovered: &str) -> bool {
    fn basename(s: &str) -> &str {
        Path::new(s)
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or(s)
    }
    declared == recovered || basename(declared) == basename(recovered)
}

fn is_caller(id: &str, fields: &Fields) -> bool {
    let tokens = fields
        .get("CL")
        .map(|cl| command_tokens(cl))
        .unwrap_or_default();
    let dorado = fields
        .get("PN")
        .is_some_and(|pn| is_dorado_program_identity(pn))
        || is_dorado_program_identity(id)
        || tokens
            .first()
            .is_some_and(|s| is_dorado_program_identity(s));
    if !dorado {
        return false;
    }
    match tokens.get(1).map(String::as_str) {
        Some("basecaller" | "duplex") => true,
        // Do not let an aligner, demux, or other Dorado command become a caller.
        Some(_) => false,
        None => matches!(id.split('.').next(), Some("basecaller" | "duplex")),
    }
}

fn ancestor_caller<'a>(
    start: &str,
    programs: &'a BTreeMap<String, Fields>,
) -> anyhow::Result<Option<&'a str>> {
    let mut seen = BTreeSet::new();
    let mut id = start;
    let mut caller = None;
    loop {
        if !seen.insert(id) {
            bail!("cyclic program chain at {id:?}");
        }
        let (key, fields) = programs
            .get_key_value(id)
            .with_context(|| format!("unknown program chain member {id:?}"))?;
        if caller.is_none() && is_caller(key, fields) {
            caller = Some(key.as_str());
        }
        match fields.get("PP") {
            Some(parent) => id = parent,
            None => break,
        }
    }
    Ok(caller)
}

fn models(fields: &Fields) -> Vec<String> {
    let tokens = fields
        .get("CL")
        .map(|s| command_tokens(s))
        .unwrap_or_default();
    option_values(
        &tokens,
        &["--modified-bases-models", "--modified-bases-model"],
    )
    .into_iter()
    .flat_map(|s| {
        s.split(',')
            .filter(|s| !s.is_empty())
            .map(str::to_owned)
            .collect::<Vec<_>>()
    })
    .collect()
}

fn automatic_modifications(tokens: &[String]) -> Vec<&str> {
    let mut values = Vec::new();
    let mut collecting = false;
    for token in tokens {
        if token == "--modified-bases" {
            collecting = true;
            continue;
        }
        if let Some(value) = token.strip_prefix("--modified-bases=") {
            values.extend(value.split(','));
            collecting = true;
            continue;
        }
        if token.starts_with('-') {
            collecting = false;
        } else if collecting {
            values.push(token.as_str());
        }
    }
    values
}

fn threshold(fields: &Fields) -> anyhow::Result<Option<f64>> {
    let tokens = fields
        .get("CL")
        .map(|s| command_tokens(s))
        .unwrap_or_default();
    let values = option_values(&tokens, &["--modified-bases-threshold"]);
    if tokens
        .iter()
        .any(|s| s == "--modified-bases-threshold" || s.starts_with("--modified-bases-threshold="))
        && values.is_empty()
    {
        bail!("invalid @PG --modified-bases-threshold argument");
    }
    let mut parsed = Vec::new();
    for s in values {
        let t: f64 = s
            .parse()
            .context("invalid @PG --modified-bases-threshold")?;
        if !t.is_finite() || !(0.0..=1.0).contains(&t) {
            bail!("invalid @PG --modified-bases-threshold {s:?}");
        }
        parsed.push(t);
    }
    parsed.sort_by(f64::total_cmp);
    parsed.dedup_by(|a, b| a.total_cmp(b).is_eq());
    if parsed.len() > 1 {
        bail!("conflicting @PG --modified-bases-threshold values");
    }
    Ok(parsed.first().copied())
}

fn ds_value(fields: &Fields, key: &str) -> anyhow::Result<Option<String>> {
    let values = fields
        .get("DS")
        .into_iter()
        .flat_map(|s| s.split_whitespace())
        .filter_map(|s| s.split_once('='))
        .filter(|(k, _)| *k == key)
        .map(|(_, v)| v)
        .collect::<BTreeSet<_>>();
    if values.len() > 1 {
        bail!("conflicting @RG {key} fields");
    }
    Ok(values
        .first()
        .filter(|s| !s.is_empty())
        .map(|s| (*s).to_owned()))
}

fn resolve(
    header: &sam::Header,
    contexts: &ReadContexts,
    request: &Request<'_>,
) -> anyhow::Result<ResolvedProvenance> {
    let mut writer = sam::io::Writer::new(Vec::new());
    writer.write_header(header)?;
    let bytes = writer.into_inner();
    let text = std::str::from_utf8(&bytes).context("non UTF-8 source header")?;
    let mut programs = BTreeMap::<String, Fields>::new();
    let mut groups = BTreeMap::<String, Fields>::new();
    for line in text.lines() {
        let mut parts = line.split('\t');
        let tag = parts.next().unwrap_or_default();
        if !matches!(tag, "@PG" | "@RG") {
            continue;
        }
        let fields: Fields = parts
            .filter_map(|s| s.split_once(':'))
            .map(|(k, v)| (k.to_owned(), v.to_owned()))
            .collect();
        let id = fields
            .get("ID")
            .context("source PG/RG record has no ID")?
            .clone();
        if tag == "@PG" {
            programs.insert(id, fields);
        } else {
            groups.insert(id, fields);
        }
    }
    let callers = programs
        .iter()
        .filter(|(id, f)| is_caller(id, f))
        .map(|(id, _)| id.as_str())
        .collect::<Vec<_>>();
    let mut evidence = DoradoProvenanceEvidence {
        canonical_header_sha256: format!("sha256:{:x}", Sha256::digest(&bytes)),
        primary_records_checked: contexts.values().sum(),
        used_read_groups: BTreeMap::new(),
        ungrouped_primary_records: 0,
        caller_program_ids: Vec::new(),
        model_sources: Vec::new(),
        mod_code: request.mod_code.to_owned(),
        emission_policy: DoradoEmissionPolicy::Unavailable,
        emission_policy_basis: None,
        command_thresholds: Vec::new(),
    };
    let mut caller_ids = BTreeSet::new();
    let mut model_sources = BTreeSet::new();
    let mut versions = BTreeSet::new();
    let mut all_bound = !contexts.is_empty();
    let mut all_versions = true;
    let mut all_models = true;
    let mut all_numeric = true;
    let mut all_motif = true;
    let mut motif_basis = None;
    for ((rg, pg), count) in contexts {
        let group = match rg {
            Some(id) => {
                evidence.used_read_groups.insert(
                    id.clone(),
                    evidence.used_read_groups.get(id).copied().unwrap_or(0) + count,
                );
                Some(
                    groups
                        .get(id)
                        .with_context(|| format!("unknown read group {id:?}"))?,
                )
            }
            None => {
                evidence.ungrouped_primary_records += count;
                if !groups.is_empty() {
                    all_bound = false;
                }
                None
            }
        };
        let group_pg = group.and_then(|g| g.get("PG"));
        let read_caller = pg
            .as_deref()
            .map(|p| ancestor_caller(p, &programs))
            .transpose()?;
        let group_caller = group_pg
            .map(|p| ancestor_caller(p, &programs))
            .transpose()?;
        if let (Some(a), Some(b)) = (read_caller, group_caller) {
            if a != b {
                bail!("conflicting read and read-group program provenance");
            }
        }
        let selected = if let Some(c) = read_caller {
            c
        } else if let Some(c) = group_caller {
            c
        } else if callers.len() == 1 {
            ancestor_caller(callers[0], &programs)?
        } else {
            None
        };
        let Some(caller) = selected else {
            all_bound = false;
            all_versions = false;
            all_models = false;
            all_numeric = false;
            all_motif = false;
            continue;
        };
        caller_ids.insert(caller.to_owned());
        let fields = &programs[caller];
        let version = fields
            .get("VN")
            .filter(|s| !s.is_empty() && *s != "unknown");
        if let Some(v) = version {
            versions.insert(v.clone());
        } else {
            all_versions = false;
        }
        let pg_models = models(fields);
        let pg_verified = pg_models.iter().any(|m| model_matches(request.model_id, m));
        if !pg_models.is_empty() && !pg_verified {
            bail!(
                "declared Dorado model {:?} conflicts with @PG {caller:?} model arguments {:?}",
                request.model_id,
                pg_models
            );
        }
        if pg_verified {
            model_sources.insert(format!("PG:{caller}"));
        }
        let mut rg_verified = false;
        if let Some(group) = group {
            if let Some(value) = ds_value(group, "modbase_models")? {
                rg_verified = value.split(',').any(|m| model_matches(request.model_id, m));
                if !rg_verified {
                    bail!(
                        "declared Dorado model {:?} conflicts with @RG {:?} modbase_models",
                        request.model_id,
                        rg
                    );
                }
                model_sources.insert(format!("RG:{}", rg.as_deref().expect("present group")));
            }
            if let Some(base) = ds_value(group, "basecall_model")? {
                let tokens = fields
                    .get("CL")
                    .map(|s| command_tokens(s))
                    .unwrap_or_default();
                if let Some(cli_base) = tokens.get(2) {
                    if cli_base.contains('@')
                        && !cli_base.contains(',')
                        && !model_matches(&base, cli_base)
                    {
                        bail!("@RG basecall_model conflicts with its calling @PG model");
                    }
                }
                if rg_verified
                    && !Path::new(request.model_id)
                        .file_name()
                        .and_then(|s| s.to_str())
                        .unwrap_or(request.model_id)
                        .starts_with(&format!("{base}_"))
                {
                    bail!("@RG basecall_model conflicts with its modified-base model");
                }
            }
        }
        let model_verified = pg_verified || rg_verified;
        let tokens = fields
            .get("CL")
            .map(|s| command_tokens(s))
            .unwrap_or_default();
        let automatic = automatic_modifications(&tokens);
        if model_verified
            && request.model_id.ends_with("_m6A_DRACH@v1")
            && !automatic.is_empty()
            && !automatic.contains(&"m6A_DRACH")
        {
            bail!("@PG --modified-bases conflicts with the @RG/declared m6A_DRACH model");
        }
        all_models &= model_verified;
        let numeric = threshold(fields)?;
        if let Some(t) = numeric {
            evidence.command_thresholds.push(t);
        } else {
            all_numeric = false;
        }
        let basis = version.filter(|_| model_verified).and_then(|v| {
            dorado_motif_unfiltered_basis(
                v,
                request.model_id,
                request.candidate_rule,
                request.mod_code,
                request.chemistry,
            )
        });
        all_motif &= basis.is_some();
        if let Some(b) = basis {
            motif_basis = Some(b.to_owned());
        }
    }
    if versions.len() > 1 {
        bail!("source-linked Dorado caller records contain conflicting versions: {versions:?}");
    }
    let recovered_version = versions.first();
    if let Some(v) = recovered_version {
        if request.caller_version != "unknown" && request.caller_version != v {
            bail!(
                "declared Dorado caller version {:?} conflicts with @PG VN {:?}",
                request.caller_version,
                v
            );
        }
    }
    evidence.command_thresholds.sort_by(f64::total_cmp);
    evidence
        .command_thresholds
        .dedup_by(|a, b| a.total_cmp(b).is_eq());
    if evidence.command_thresholds.len() > 1 {
        bail!("source-linked Dorado callers contain conflicting --modified-bases-threshold values");
    }
    let recovered_threshold = evidence.command_thresholds.first().copied();
    if let (Some(a), Some(b)) = (request.source_emission_threshold, recovered_threshold) {
        if a.total_cmp(&b).is_ne() {
            bail!("declared Dorado source emission threshold {a} conflicts with @PG --modified-bases-threshold {b}");
        }
    }
    let motif_verified = all_bound && all_models && all_versions && all_motif;
    let source_emission_threshold = if motif_verified {
        if request.source_emission_threshold.is_some() {
            bail!(
                "source emission threshold is not applicable to this verified Dorado motif model"
            );
        }
        evidence.emission_policy = DoradoEmissionPolicy::NotApplicableMotif;
        evidence.emission_policy_basis = motif_basis;
        None
    } else {
        let t = if all_numeric {
            recovered_threshold
        } else {
            None
        }
        .or(request.source_emission_threshold);
        if t.is_some() {
            evidence.emission_policy = DoradoEmissionPolicy::ExplicitThreshold;
        }
        t
    };
    let caller_version = if all_versions {
        recovered_version.cloned()
    } else {
        None
    }
    .unwrap_or_else(|| request.caller_version.to_owned());
    let verified = all_bound
        && all_versions
        && all_models
        && (motif_verified || all_numeric && recovered_threshold.is_some());
    let declared = (request.caller_version != "unknown"
        || request.source_emission_threshold.is_some())
        && caller_version != "unknown"
        && source_emission_threshold.is_some();
    let status = if verified {
        ProvenanceStatus::VerifiedFromPg
    } else if declared {
        ProvenanceStatus::UserDeclared
    } else {
        ProvenanceStatus::Unavailable
    };
    let mut summary = DoradoPgProvenance {
        dorado_program_records: caller_ids.len(),
        caller_versions: versions.into_iter().collect(),
        source_emission_thresholds: evidence.command_thresholds.clone(),
        ..DoradoPgProvenance::default()
    };
    for id in &caller_ids {
        let f = &programs[id];
        summary.model_ids.extend(models(f));
        if let Some(cl) = f.get("CL") {
            summary.command_lines.push(cl.clone());
        }
    }
    summary.model_ids.sort();
    summary.model_ids.dedup();
    evidence.caller_program_ids = caller_ids.into_iter().collect();
    evidence.model_sources = model_sources.into_iter().collect();
    Ok(ResolvedProvenance {
        caller_version,
        source_emission_threshold,
        status,
        evidence,
        summary,
        input_len: 0,
        input_modified: None,
    })
}

/// Scan source identities without collecting observations. The second importer pass
/// uses the resolved global threshold; heterogeneous source policies must fail first.
pub(crate) fn inspect(
    path: &Path,
    min_mapq: u8,
    request: &Request<'_>,
) -> anyhow::Result<ResolvedProvenance> {
    let file =
        File::open(path).with_context(|| format!("open Dorado provenance source {path:?}"))?;
    let stamp = file.metadata()?;
    let mut reader = bam::io::Reader::new(file);
    let header = reader.read_header()?;
    let mut contexts = ReadContexts::new();
    for result in reader.records() {
        let record = result?;
        let flags = record.flags();
        if flags.is_unmapped()
            || flags.is_secondary()
            || flags.is_supplementary()
            || record.mapping_quality().map(u8::from).unwrap_or(0) < min_mapq
        {
            continue;
        }
        let mut rg = None;
        let mut pg = None;
        for field in record.data().iter() {
            let (tag, value) = field?;
            let target = match tag {
                Tag::READ_GROUP => &mut rg,
                Tag::PROGRAM => &mut pg,
                _ => continue,
            };
            if target.is_some() {
                bail!("duplicate RG/PG source tag on primary record");
            }
            let Value::String(s) = value else {
                bail!("RG/PG source tag must have type Z");
            };
            let s = std::str::from_utf8(s.as_ref())?;
            if s.is_empty() || s.chars().any(char::is_control) {
                bail!("invalid RG/PG source identity");
            }
            *target = Some(s.to_owned());
        }
        *contexts.entry((rg, pg)).or_default() += 1;
    }
    let mut resolved = resolve(&header, &contexts, request)?;
    resolved.input_len = stamp.len();
    resolved.input_modified = stamp.modified().ok();
    Ok(resolved)
}
