use std::collections::HashMap;

use crate::model::Transcript;

use super::StrandMode;

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
/// Chromosome and optional strand key for an interval partition.
pub struct PartitionKey {
    /// Reference sequence name.
    pub chrom: String,
    /// Strand key when strand matching is enabled.
    pub strand: Option<crate::model::Strand>,
}

/// Group transcript indices by chromosome and the selected strand policy.
pub fn partition(
    transcripts: &[Transcript],
    strand_mode: StrandMode,
) -> HashMap<PartitionKey, Vec<usize>> {
    let mut parts: HashMap<PartitionKey, Vec<usize>> = HashMap::new();
    for (index, transcript) in transcripts.iter().enumerate() {
        let key = PartitionKey {
            chrom: transcript.chrom.clone(),
            strand: strand_mode.key_strand(transcript.strand),
        };
        parts.entry(key).or_default().push(index);
    }
    parts
}

#[cfg(test)]
mod tests {
    use crate::interval::sort::sort_by_coord;
    use crate::interval::test_support::make_tx;
    use crate::model::Strand;

    use super::*;

    #[test]
    fn partition_splits_by_chrom_only_when_ignore_strand() {
        let mut transcripts = vec![
            make_tx("chr1", Strand::Plus, 10, 20, "a"),
            make_tx("chr1", Strand::Minus, 11, 21, "b"),
            make_tx("chr2", Strand::Plus, 0, 1, "c"),
        ];
        sort_by_coord(&mut transcripts);

        let parts = partition(&transcripts, StrandMode::Ignore);
        assert_eq!(parts.len(), 2);

        let chr1 = parts
            .get(&PartitionKey {
                chrom: "chr1".to_owned(),
                strand: None,
            })
            .unwrap();
        assert_eq!(chr1.len(), 2);
    }

    #[test]
    fn partition_splits_by_chrom_and_strand_when_match_strand() {
        let mut transcripts = vec![
            make_tx("chr1", Strand::Plus, 10, 20, "a"),
            make_tx("chr1", Strand::Minus, 11, 21, "b"),
        ];
        sort_by_coord(&mut transcripts);

        let parts = partition(&transcripts, StrandMode::Match);
        assert_eq!(parts.len(), 2);
    }
}
