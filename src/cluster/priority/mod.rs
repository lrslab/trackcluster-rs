//! Non-destructive prioritization of novel, stranded, multi-exon chains.
//! Discovery and counting have already finished. This stage never reassigns reads.
mod competition;
mod context;
mod forest;
mod policy;
mod recovery;
mod review;

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use anyhow::{ensure, Context};

use crate::cluster::evidence::{self, Decision, Thresholds};
use crate::io::fasta::IndexedFasta;
use crate::model::{JunctionSignature, Transcript};
use context::ContextIndex;
pub(crate) use context::Features;

#[derive(Clone, Copy, Debug, clap::ValueEnum)]
pub(crate) enum Profile {
    /// Recover missing annotated chains in an incomplete guide.
    Incomplete,
    /// Seek independent long-read support outside a comprehensive guide.
    Complete,
}

impl Profile {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Incomplete => "incomplete",
            Self::Complete => "complete",
        }
    }
}

pub(crate) struct Group {
    pub key: JunctionSignature,
    /// Positive endpoint variants, representative first, or one recovered model.
    pub indices: Vec<usize>,
    pub support: f64,
    best: f64,
    pub passed: bool,
}

impl Group {
    pub(crate) fn recovered(&self) -> bool {
        self.support == 0.
    }
    pub(crate) fn signature(&self) -> String {
        let introns = self
            .key
            .introns
            .iter()
            .map(|iv| format!("{}-{}", iv.start.get(), iv.end.get()))
            .collect::<Vec<_>>()
            .join(",");
        format!("{}:{}:{introns}", self.key.chrom, self.key.strand.as_char())
    }
}

pub(crate) struct Ranked {
    pub group: Group,
    pub features: Features,
    pub score: f64,
    pub margins: forest::Margins,
    pub novel_bonus: f32,
    pub evidence_penalty: f32,
    pub caution: String,
    pub gaps: Vec<evidence::SuspectGap>,
    pub review: bool,
    pub flags: Vec<&'static str>,
}

pub(crate) struct Ranking {
    pub rows: Vec<Ranked>,
    pub cutoff: f64,
    pub core_cutoff: f64,
    pub review_threshold: f32,
    pub core_threshold: f32,
    pub version: &'static str,
}

pub(crate) fn counts(path: &Path, models: &[Transcript]) -> anyhow::Result<Vec<f64>> {
    let mut reader = csv::Reader::from_path(path)?;
    ensure!(
        reader.headers()?.iter().eq(["gene", "isoform_id", "count"]),
        "expected the native gene,isoform_id,count CSV header"
    );
    let mut values = HashMap::new();
    for row in reader.records() {
        let row = row?;
        let id = &row[1];
        let x: f64 = row[2]
            .parse()
            .with_context(|| format!("invalid support for {id:?}"))?;
        ensure!(
            x.is_finite() && x >= 0. && x <= f32::MAX as f64,
            "invalid support for {id:?}"
        );
        ensure!(
            !id.trim().is_empty() && values.insert(id.to_owned(), x).is_none(),
            "empty or duplicated count ID {id:?}"
        );
    }
    let mut out = Vec::with_capacity(models.len());
    for tx in models {
        let v = values
            .remove(&tx.name)
            .with_context(|| format!("missing count or duplicate model {:?}", tx.name))?;
        out.push(v);
    }
    ensure!(
        values.is_empty(),
        "count CSV includes IDs absent from the input catalog"
    );
    Ok(out)
}

fn groups(
    models: &[Transcript],
    weights: &[f64],
    audits: &[Decision],
) -> anyhow::Result<Vec<Group>> {
    let mut buckets = BTreeMap::<JunctionSignature, Vec<usize>>::new();
    for (i, tx) in models.iter().enumerate() {
        if weights[i] > 0. && audits[i].class == "novel_chain" {
            buckets.entry(tx.junction_signature()).or_default().push(i);
        }
    }
    buckets
        .into_iter()
        .map(|(key, mut indices)| {
            indices.sort_unstable_by(|&i, &j| {
                weights[j]
                    .total_cmp(&weights[i])
                    .then_with(|| models[i].tx_start.cmp(&models[j].tx_start))
                    .then_with(|| models[i].tx_end.cmp(&models[j].tx_end))
                    .then_with(|| models[i].name.cmp(&models[j].name))
            });
            let best = weights[indices[0]];
            let passed = indices.iter().any(|&i| audits[i].reasons.is_empty());
            // Fixed order and compensated summation keep small fractional counts.
            let (mut sum, mut correction) = (0., 0.);
            for &i in &indices {
                let next = sum + weights[i];
                correction += (sum - next) + weights[i];
                sum = next;
            }
            let support = sum + correction;
            ensure!(
                support <= f32::MAX as f64,
                "chain support exceeds the score input range"
            );
            Ok(Group {
                key,
                indices,
                support,
                best,
                passed,
            })
        })
        .collect()
}

pub(crate) fn rank(
    models: &mut Vec<Transcript>,
    weights: &[f64],
    reference: &Path,
    bam: &Path,
    genome: &mut IndexedFasta,
    profile: Profile,
    recover: bool,
) -> anyhow::Result<Ranking> {
    ensure!(
        models.len() == weights.len(),
        "catalog and support lengths differ"
    );
    let mut context = ContextIndex::default();
    let original = models.len();
    if recover {
        context.supplemental = recovery::nominate(models, reference, bam)?;
    }
    // One shared audit pass. Extra hypotheses do not compete as parents
    // of native models. All original counts and candidate rows are kept.
    let audits = evidence::evaluate_with(
        models,
        reference,
        bam,
        genome,
        30,
        Thresholds {
            min_chain: 5,
            min_end: 3,
            min_clean: 2,
            min_fraction: 0.2,
        },
        &mut context,
    )?;
    context.finalize();
    let scorer = forest::Scorer::load(profile)?;
    let mut rows = Vec::new();
    let (review_threshold, core_threshold) = scorer.thresholds();
    let extra = (original..models.len()).map(|i| Group {
        key: models[i].junction_signature(),
        indices: vec![i],
        support: 0.0,
        best: 0.0,
        passed: audits[i].reasons.is_empty(),
    });
    for group in groups(&models[..original], weights, &audits)?
        .into_iter()
        .chain(extra)
    {
        let i = group.indices[0];
        let features = context.features(&group, &models[i], &audits[i], genome)?;
        if group.recovered() && !recovery::eligible(&features) && !recovery::additional(&features) {
            continue;
        }
        let caution = policy::Caution::from_features(&features, profile);
        let mut margins = scorer.predict(&features, caution.unstable)?;
        let gaps = audits[i].suspect_gaps.clone();
        let decision = review::Decision::evaluate(
            &features,
            profile,
            caution,
            !gaps.is_empty(),
            margins.retention,
            (review_threshold, core_threshold),
        );
        margins.priority = margins.priority + decision.novel_bonus - decision.penalty;
        let score = decision.score(margins.priority, !gaps.is_empty());
        rows.push(Ranked {
            group,
            features,
            score,
            margins,
            novel_bonus: decision.novel_bonus,
            evidence_penalty: decision.penalty,
            caution: decision.labels(caution),
            gaps,
            review: decision.review,
            flags: audits[i].reasons.clone(),
        });
    }
    rows.sort_unstable_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then_with(|| a.group.key.cmp(&b.group.key))
    });
    Ok(Ranking {
        rows,
        cutoff: policy::REVIEW,
        core_cutoff: policy::CORE,
        review_threshold,
        core_threshold,
        version: forest::VERSION,
    })
}
