pub mod cluster_overlap;
pub mod clusterj;
mod ends;
pub(crate) mod evidence;
mod introns;
pub mod output;
pub(crate) mod priority;
pub(crate) mod refinement;
pub mod representative;
pub mod result;
mod sites;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum ClusterMode {
    #[default]
    Clusterj,
    Cluster,
}

impl ClusterMode {
    pub(crate) fn has_sl_evidence(self, score: u32, cutoff: i64) -> bool {
        cutoff >= 0
            && match self {
                Self::Clusterj => i64::from(score) > cutoff,
                Self::Cluster => i64::from(score) >= cutoff,
            }
    }
}
