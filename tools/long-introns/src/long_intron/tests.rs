use super::splice::{Call, Index, PathInfo};
use super::stream::replacement;
fn path(s: &str, c: &str) -> PathInfo {
    PathInfo::parse(s, c).unwrap()
}
fn gate(ix: &Index, old: &PathInfo, new: &str) -> (&'static str, Call) {
    let mut d = Call::default();
    let v = ix.judge(old, &path("101", new), false, 200000, &mut d);
    (v, d)
}
#[test]
fn cigar_reference_and_query_axes() {
    let p = path("101", "21S10M2D20M1I2=250000N8=1X16=17S");
    assert_eq!(p.gaps, vec![(134, 250134)]);
    assert_eq!(p.clips, [21, 17]);
    assert_eq!(p.hi, 250159);
    assert_eq!(p.query, 96);
    assert_eq!(p.standard_cigar(), "21S10M2D20M1I2M250000N25M17S");
    assert!(PathInfo::parse("101", "4M0X").is_err());
    assert!(PathInfo::parse("0", "5M").is_err());
    assert!(PathInfo::parse("1", "4294967296M").is_err());
    assert!(!path("10", "4=500N7D500N5=").aligned_exons);
}
#[test]
fn stranded_clips_and_tolerance() {
    let mut ix = Index::default();
    ix.fixture((150, 250150), "a");
    let old = path("101", "50M50S");
    assert!(ix.choose(&old).right.contains(&(150, 250150)));
    assert!(ix.choose(&path("101", "35M20S")).any());
    assert!(!ix.choose(&path("101", "34M20S")).any());
    assert!(!ix.choose(&path("101", "50M14S")).any());
    assert!(ix
        .choose(&path("250151", "50S50M"))
        .left
        .contains(&(150, 250150)));
    assert!(!ix.choose(&path("101", "50M250000N50M")).any());
    let mut d = Call::default();
    assert_eq!(
        ix.judge(&old, &path("101", "50=250000N50="), true, 200000, &mut d),
        "replace"
    );
    assert_eq!(d.edge, "five");
    assert_eq!(d.anchor, 15);
    assert_eq!(d.gain, 50);
}
#[test]
fn require_anchored_gain_and_one_gene() {
    let mut ix = Index::default();
    ix.fixture((150, 250150), "a");
    let p = path("101", "50M50S");
    assert_eq!(gate(&ix, &p, "50=250000N11=4X35=").0, "weak_anchor");
    assert_eq!(gate(&ix, &p, "50=250000N12=3X35=").0, "replace");
    assert_eq!(gate(&ix, &p, "50=250000N50=").0, "replace");
    assert_eq!(gate(&ix, &p, "50=250001N50=").0, "not_predicted_boundary");
    assert_eq!(gate(&ix, &p, "50=200000N50=").0, "no_new_long");
    assert_eq!(gate(&ix, &p, "39D11=250000N50=39S").0, "weak_anchor");
    assert_eq!(
        gate(&ix, &p, "35D15=250000N44=41S").0,
        "little_terminal_gain"
    );
    assert_eq!(
        gate(&ix, &p, "50=250000N15=220000N35=").0,
        "other_long_junction"
    );
    ix.fixture((250165, 470165), "b");
    assert_eq!(gate(&ix, &p, "50=250000N15=220000N35=").0, "gene_ambiguity");
    ix.fixture((150, 250150), "b");
    assert_eq!(gate(&ix, &p, "50=250000N50=").0, "gene_ambiguity");
}
#[test]
fn internal_break_and_annotation_veto() {
    let mut ix = Index::default();
    ix.fixture((150, 250150), "a");
    let p = path("101", "50M125000N3M124997N50M");
    assert!(ix.choose(&p).internal.contains(&(150, 250150)));
    assert_eq!(gate(&ix, &p, "50=250000N50=3S").0, "replace");
    ix.fixture((150, 125150), "b");
    assert_eq!(gate(&ix, &p, "50=250000N50=3S").0, "annotated_loss");
    let t = path("101", "80M125000N10M124900N110M");
    assert!(ix.choose(&t).any());
    let p = path("101", "50M100N25M249875N10M100N40M");
    assert_eq!(gate(&ix, &p, "50=250000N75=").0, "other_old_junction_loss");
}
#[test]
fn protect_basecall_tags_and_discard_stale_alignment_fields() {
    let a="r\t16\tI\t11\t60\t10S12M\t*\t0\t0\tATA\tHII\tMM:Z:A+a,0;\tML:B:C,224\tMN:i:3\tRG:Z:old\tts:i:100\tSA:Z:old\tNM:i:9\tMD:Z:old\tAS:i:11";
    let b = "x\t16\tI\t9\t47\t3=\t*\t0\t0\tATA\t*\tNM:i:0\tMD:Z:3\tts:A:-\tSA:Z:other";
    let v = replacement(
        &a.split('\t').collect::<Vec<_>>(),
        &b.split('\t').collect::<Vec<_>>(),
        "3M",
    );
    assert_eq!(v,"r\t16\tI\t9\t47\t3M\t*\t0\t0\tATA\tHII\tMM:Z:A+a,0;\tML:B:C,224\tMN:i:3\tRG:Z:old\tts:i:100\tNM:i:0\tMD:Z:3");
}
