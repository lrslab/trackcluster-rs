use crate::model::Transcript;

fn span_len(tx: &Transcript) -> u32 {
    tx.tx_end.get() - tx.tx_start.get()
}

pub fn better_representative(candidate: &Transcript, current: &Transcript) -> bool {
    let candidate_len = span_len(candidate);
    let current_len = span_len(current);

    if candidate_len != current_len {
        return candidate_len > current_len;
    }

    candidate.name < current.name
}

#[cfg(test)]
mod tests {
    use crate::model::{Strand, Transcript};

    use super::*;

    fn make_tx(start: u32, end: u32, name: &str) -> Transcript {
        crate::test_support::transcript("chr1", Strand::Plus, name, &[(start, end)], &[])
    }

    #[test]
    fn length_precedes_name_in_representative_selection() {
        let current = make_tx(0, 10, "b");
        // Oppose name and length so sorting by name alone cannot pass.
        assert!(better_representative(&make_tx(0, 20, "z"), &current));
        assert!(!better_representative(&make_tx(0, 5, "a"), &current));
        assert!(better_representative(&make_tx(0, 10, "a"), &current));
        assert!(!better_representative(&make_tx(0, 10, "z"), &current));
    }
}
