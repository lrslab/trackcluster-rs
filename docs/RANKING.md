# Prioritizing novel splice chains for review

`rank-isoforms` creates a non-destructive review list for **one direct RNA library** after `flow`. The raw catalog and counts remain available for rescue. Pick a profile based on your annotation and scientific question before looking at validation data.

| Profile | Use it when | PacBio endpoint during development |
| --- | --- | --- |
| `incomplete` | The guide omits many known transcripts | A masked reference intron chain observed in at least two matched PacBio molecules |
| `complete` | You have a comprehensive guide and are investigating additional structures | An unannotated chain observed in at least two matched PacBio molecules |

```bash
trackcluster rank-isoforms \
  --isoform out/sample_isoform.bed \
  --counts out/sample_isoform_count.csv \
  --reference reference.bed \
  --genome genome.fa \
  --bam reads.bam \
  --profile incomplete \
  --out candidates.tsv \
  --core-bed joint.bed \
  --review-bed first_1000.bed --top-k 1000 \
  --rescue-bed additional.bed
```

The TSV always contains the complete queue. The core shortlist targets recovery in two other assays. Use `--review-bed first_1000.bed --top-k 1000` for a fixed queue of up to 1,000 candidates. For a broader review tier covering weakly supported candidates, omit `--top-k`. The budget changes only the review BED. Omit `--rescue-bed` for a pure reranking of positive native models. All BED outputs are optional. Add `--features` for the exact numeric model inputs. The Rust binary embeds every required model. Running the command requires no Python packages.

Use the same BED guide and unfiltered native catalog used in discovery, the matching `gene,isoform_id,count` CSV, a genomic FASTA with `.fai` and the original transcript-oriented BAM with sequences. The coordinate systems, contig spellings and strands must agree. The BAM does not require an index. Supply exactly one finite, nonnegative count per catalog ID. A zero count does not nominate a variant. Each primary alignment must identify a molecule. The audit rejects repeated primary query names among matching novel chains. Supply deduplicated input.

## Reading the result

Each eligible candidate has a distinct chromosome, strand and ordered list of positive-length introns. Introns use zero-based, half-open genomic coordinates. Single-exon models and spliced chains already in the guide are out of scope. Alternate ends and different gene assignments for the same chain share one review slot. Their positive native counts are summed. The highest-count model represents the chain, breaking ties by genomic start, end and ID. Ties in the final score are ordered by chain key for reproducible export.

| TSV field | Meaning |
| --- | --- |
| `rank`, `model`, `profile` | One-based position, embedded model family and objective |
| `score` | Effective priority within one sample and profile. Higher ranks first, with ambiguity warnings ordered last |
| `cutoff`, `review` | Inclusive effective threshold of 1 and membership in the broad tier |
| `chain` | For example `chr1:-:120-160,220-300`. Introns are always in genomic order |
| `representative_id`, `isoform_ids_json` | Representative and a JSON array of positive variant IDs, representative first, or one recovery ID |
| `native_support` | Sum of positive support across native variants, zero for additional nominations |
| `exact_chain_reads`, `end_reads` | Eligible primary alignments bearing the entire uncorrected chain and the subset ending within 25 nt of the representative 3′ end |
| `novel_introns` | Introns absent on this strand from the supplied guide |
| `any_pass_filter` | At least one variant or the recovered representative would pass the default `filter-isoforms` audit |
| `representative_flags` | Reasons that the representative alone would fail that audit |
| `origin` | `native` for a counted chain, `recovered` for a nomination from raw alignments |
| `model_margin` | Within-tier priority after any support bonus and weak-flank penalty |
| `splice_like_gaps` | Zero-based seed intervals and read support such as `205-225:5/8` for five exact and eight including nearby gaps |
| `core_cutoff`, `core` | Inclusive effective threshold of 2 and membership in the smaller shortlist. Core members also have `review=1` |
| `rc2_margin` | Frozen priority-v2 tree output before its original deletion rule |
| `joint_margin`, `confirmation_margin` | Outputs of the frozen priority-v3 order and confirmation models |
| `exact_bonus` | Contribution to the rc.3 margin from doublings of 1 plus exact whole-chain support |
| `retention_margin` | Frozen numerical signal for the tier decisions, subject to the evidence gates below |
| `review_threshold`, `core_threshold` | Inclusive default thresholds. Use `review` and `core` to include vetoes and exceptions |
| `caution` | Comma-separated structural or flank warnings. Check `splice_like_gaps` independently |
| `terminal3` | Greatest read count of a single parent adding exactly one 3′ intron with its donor within 20 nt of the end. Used outside the tree input vector |
| `rc3_margin` | Original within-tier margin, including the exact-read step and recurrent flank penalty. A new nomination may have had no corresponding rc.3 row |
| `transfer_margin` | Additional tree output for `complete`, empty for `incomplete` |
| `novel_bonus` | 0.375 for a replicated clean novel path, otherwise 0 |
| `evidence_penalty` | One unit for the profile-specific risk described below, otherwise 0 |

The core and review BED files each contain one representative per selected chain in rank order. A fixed budget can split a tie, admit rows outside the tier or omit rows inside it. The TSV and its `review` field are independent of that budget. Empty review sets produce an empty BED. The TSV retains its header even when there are no eligible chains.

The score has **no probability or false discovery rate interpretation**. A high priority reflects detectability by matched PacBio and ONT cDNA assays in development. Abundance, read truncation, platform and library depth all affect this. A replicated fragment can still be a fragment. Do not interpret the representative's ends as validated transcript boundaries. For a strict artifact screen use `filter-isoforms` separately. Keep lower-ranked calls available for rare-isoform work.

## How priority-v4 orders the list

The original 29 columns stay in place. Four diagnostic columns precede the optional 74 features. Read columns by name. A numeric score should only be compared within one profile, library and release.

First evaluate support and determine a tier. Recurrent splice-like deletions are always outside review. Strong competing parents still trigger the original warnings below. Use `review` and `core` for tier membership. Comparing a margin with a threshold alone misses both explicit exclusions and the limited extensions below. Then sort by `model_margin` within each tier. The fixed-budget export can reach beyond review when few candidates qualify.

| Score interval | Review position |
| --- | --- |
| [2, 3) | Core |
| [1.5, 2) | Ordinary broad review |
| [1.125, 1.5) | Deferred broad review including supported alternatives and eligible paths with no exact observation |
| [1, 1.125) | Evidence-supported extensions below the ordinary margin floor |
| [0, 1) | Remaining ordinary candidates |
| (−1, 0) | Deferred candidates outside review |
| Below −1 | Splice-like deletions |

The fraction of the interval is `(1 + m / (1 + abs(m))) / 2` for margin `m`. Gap rows instead use `-2 + m / (1 + max(0, m))`. The implementation uses float64 for the interval transformation and float32 for model calculations.

### Assigned support without an exact observation

A group of partial or corrected reads can give a large `native_support` yet leave `exact_chain_reads` at zero. The TSV marks every such row `no_exact_chain`. These rows stay out of core, even with high margins. A whole-path internal omission relative to any observed longer molecule or a visible transcript, or a local `missing_gap` of 1–60 nt, excludes a zero-exact row from both tiers and marks it `unobserved_omission`.

Starting at 3 assigned reads, the confirmation margin must also meet a profile-specific floor. A conflict is any missing guide splice, a noncanonical splice, a competitor at the next donor, extension at both ends, a guide fragment with a longer path, or a lack of both a shifted path and complete local junction and pair coverage. The extra floor is −4.5 for `complete` and −2 for `incomplete`. With a conflict the corresponding floors are −4 and −1. A failed floor gives `assignment_conflict`. Fractional assignments are compared directly.

The `bracketing_paths` exception requires at least two shifted paths bracketing the same coordinate, at least two introns, at least two observations of each junction and adjacent pair, and support at both ends. At least half the introns must be known, with no omission, conflict, partial guide match, nearby next donor or guide shift within 3 nt. The exception waives the assignment floor and permits a margin up to one unit below the ordinary review threshold. Other structural vetoes still apply. Local evidence and shifted reads do not increment the exact count.

### Direct evidence and low-abundance chains

A clear path has an exact observation, support for both ends within 50 nt and for the 3′ end within 25 nt, canonical junctions and no stronger shifted path. It must have no local missing splice, whole-chain guide omission, nearby next donor or guide alternative within 3 nt.

- A clear chain with a novel intron, at least two introns and no partial guide match gains 0.375 if it has two exact reads, two distinct end pairs and two clean observations per novel intron. Two end pairs do not establish biological replication.
- End support can protect a clear novel path when both end enrichment fractions reach 0.8, no single parent is stronger and there is a guide 3′ end within 50 nt or a polyadenylation signal. Each new intron needs a clean flank observation, or at least half the introns must be known with two local 3′ observations. This allows up to 0.5 below the review threshold (`anchored_end_review`).
- In the incomplete profile a clear path without a raw internal omission or a recurrent weak-flank warning can qualify up to 1.5 below the threshold (`sparse_guide_review`). Require a clean observation for every novel junction, minimum junction and pair usage of 1% and either two exact reads or both reference ends at least 500 nt away.
- A singleton below the core margin with a novel intron at less than 1% local usage and no clean flank observation for at least one new intron is deferred outside review (`weak_singleton_junction`). Protected ends and eligible structural alternatives are exempt.

Neither extension bypasses a hard structural warning or a splice-like deletion. Review extensions cannot enter core. Their position after ordinary and deferred review prevents them from displacing higher-priority calls at fixed budgets.

For `complete`, the initial order margin is 0.875 times `rc3_margin` plus 0.125 times the new `transfer_margin` after the original recurrent weak-flank deduction. For `incomplete` it is `rc3_margin`. Add `novel_bonus` and subtract `evidence_penalty`. For a directly observed complete-profile chain with a new intron, the penalty is one for noncanonical splicing or a minimum clean fraction below 20%, unless strong end support or the existing weak-flank penalty already applies. Under `incomplete` a one-unit penalty applies to a directly observed contiguous guide fragment with raw extension at both ends, a 5′ extension without a guide start within 50 nt or 50% local start enrichment, or a 3′ extension lacking both a guide end within 50 nt and a polyadenylation signal. Replicated ends and supported alternatives are exempt. See [review rules](../src/cluster/priority/review.rs) for the exact conditions.


## What the model sees

The raw evidence scan uses primary, non-duplicate, QC-passing, spliced reads with mapping quality 30–254. Counts from all such reads provide competition at each splice site, minimum intron support and adjacent-pair support. Only reads with the exact whole chain contribute to whole-chain and matched-end evidence. End support across different chains compares the same outer intron in transcription order. The guide contributes known introns and pairs, terminal agreement and exact contiguous subchain status. A shared first and last junction alone does not qualify as a subchain.

`--features` appends 74 columns in model order. Lengths are in nt. `min_internal_exon` is zero for a single intron, `min_pair` falls back to the intron count of supporting reads in that case and `known_pair_fraction` is zero. `nearest_shift` is capped at 31 for no known alternative within 30 nt sharing the other boundary. Guide end distances are capped at 10,000. With no novel introns, `min_clean` equals the exact chain support. Local usage divides a junction count by the larger of the read totals at either boundary. Pair usage divides the pair count by the larger of the two intron counts. Zero read denominators use one. `poly_a_signal` tests AATAAA or ATTAAA within the 40 genomic bases upstream of the reported 3′ end. `downstream_a` counts A in the next 20 bases. Both use the transcript strand.

The first 51 features keep their priority-v2 definitions. The next nine retain their priority-v3 definitions. Each parent count uses the strongest **single** qualifying longer chain in the observed alignments on the same chromosome and strand. Neither counts nor junctions are pooled across different parents. An unreported parent can contribute. All directional terms use transcript orientation.

| Priority-v3 feature | Meaning |
| --- | --- |
| `longer5`, `longer3`, `longer_both` | Exact contiguous containment with extra introns at only the 5′ end, only the 3′ end, or both ends, respectively |
| `skip_internal` | One additional interior splice in the parent. Both flanking introns and all remaining introns agree exactly |
| `guide_skip` | Whether this interior omission is possible relative to any visible reference chain |
| `internal_span` | Sum of exon lengths between successive introns, zero for a single intron |
| `inside_exon`, `at_donor`, `past_donor` | Among 3′ extensions, the reported end is more than 20 nt before, within 20 nt of, or more than 20 nt beyond the next donor, respectively |

The last 14 features describe raw evidence. All counts use the original alignments.

| Priority-v4 feature | Meaning |
| --- | --- |
| `shifted_reads`, `shifted_peak`, `shifted_paths` | Total read count, strongest single path and distinct paths of the same length differing at just one boundary by 1–10 nt. At least two introns are required. Both outer anchors cannot be changed |
| `bracketed` | Opposite shifts were observed at the same genomic boundary. Opposing shifts at different boundaries do not qualify |
| `distinct_ends`, `distinct_starts`, `distinct_pairs`, `end_diversity` | Distinct 3′ coordinates, 5′ coordinates and paired coordinates of exact reads, then paired diversity divided by exact count |
| `novel_depth`, `novel_usage`, `novel_share` | Minimum coverage of a novel intron, minimum local usage among novel introns, and exact count divided by minimum novel depth. These are zero with no novel introns |
| `pair_share` | Exact count divided by minimum adjacent-pair coverage |
| `missing_gap` | Length of the shortest intervening guide intron between two successive observed introns, or zero. Other introns and transcript ends may differ |
| `parent_ratio` | Maximum of `longer5`, `longer3`, `longer_both` and `skip_internal` divided by the greater of 1 and the exact count |

### Reading a warning

Let `n` be the greater of 1 and exact support. End evidence is weak when fewer than two exact reads support both ends within 50 nt, fewer than three support the 3′ end within 25 nt, or that 3′ fraction is below one half. In the incomplete profile the rule for known introns also applies to a chain for which every intron is visible.

- `competing_3prime_extension` needs a parent with at least `4n` reads in the inside or near-donor group. It also needs minimum junction usage ≤2/3 (≤0.8 with a near-donor parent of at least `4n`), or the incomplete-profile known-intron condition. Strong end evidence protects an alternative end if there is also a canonical polyadenylation signal or a guide end within 50 nt. Extension past the donor alone is insufficient.
- `competing_internal_splice` needs at least `8n` reads of the internally spliced parent, weak end evidence and either minimum junction usage ≤1/3 or the incomplete-profile known-intron condition. A real retained intron can have this pattern.
- `competing_5prime_extension` needs at least `8n` reads of a 5′-only extension, fewer than two matching 5′ starts within 50 nt and a guide start farther than 50 nt.
- `recurrent_weak_flanks` requires at least three exact reads, a novel intron with no clean flanks and either noncanonical splicing, minimum usage ≤10% or a nearby guide shift of at most 6 nt. It subtracts one unit from both margins. This warning alone does not force deferral.

A `replicated_ends` warning records a possible 3′ fragment in the complete profile where repeated observations protect the call from this veto. The reported 5′ end must lie within 50 nt of a guide start on the same first junction. At least half of the observations of that junction must start locally. At least three exact reads and a strict majority must agree at both ends within 50 nt. The same minimum and fraction must support the 3′ end within 25 nt. Require at least two clean observations of each novel intron. No score is added. The remaining eligibility checks and numerical cutoffs still apply. Repeated fragments can pass this rule.

A `single_terminal_splice` warning cancels that additional protection when `terminal3` reaches four times the greater of 1 and exact support, the chain is a prefix of a visible transcript and no suffix matches. The original 3′ competition warning remains active. A suffix match establishes an annotation context for the same terminal chain, with no claim about the exact cleavage site.

An `end_supported_alternative` is eligible for deferred broad review. It must pass the review threshold in the incomplete profile, contain only visible introns, have no unsupported 5′ extension or splice-like deletion, and have exact reads matching the 3′ end within 25 nt and both ends within 50 nt. For the 3′ warning the chain must be a literal guide fragment, have at least two exact reads and avoid the local usage criterion above. For the internal warning the same omission must be possible in the guide, minimum junction usage must exceed one third, and a polyadenylation signal or a guide end within 50 nt must be present. If both warnings occur, both sets of conditions apply. The caution field identifies this evidence even when the retention margin is too low to pass.

No absolute genomic coordinates, chromosome, gene or transcript identifiers, other libraries, other callers' outputs, masked truth, PacBio or Illumina measurements enter inference. The scores were developed for transcript-oriented ONT direct RNA. Treat pooled libraries, cDNA, nonhuman samples, unusual intron lengths and different protocols as transfer applications. Review retention can fall below the development target.

## Short gaps and optional nominations

When a short intron is misaligned as a deletion, a highly supported chain can have a missing junction. A recurrent gap at a strand-consistent GT–AG, GC–AG or AT–AC motif is ambiguous. A genomic deletion is another possible explanation. Inspect the interval and the underlying molecules. The audit counts CIGAR `N` as splice and keeps `D` as deletion. See the [flank and majority rules](CLI.md#trackcluster-filter-isoforms). All such rows fall below every other score, outside both tiers. This ordering preserves the original candidates for later inspection. Both cutoffs are inclusive. The score and membership columns always refer to the complete queue.

`--rescue-bed` enables a second pass over raw evidence. Both nomination routes use the same deduplicated universe of absent chains. The operation considers chains absent from both the input models, including zero-count models, and the supplied guide. It requires two distinct primary reads of the entire chain. The endpoint pair closest in Manhattan distance to the two lower medians is selected from the observations. For the original rc.3 route, two reads must support the 3′ end within 25 nt and two must support both ends within 50 nt. The molecule and adjacent-pair counts remain independent of the presence of this option. At least 5% local usage per junction, 2% usage per adjacent pair and a whole-chain share of at least 5% relative to the strongest intron are required. A single intron requires a share of at least 20% and no competing guide boundary within 6 nt.

For that original route, new junctions must be canonical with clean flanks on at least two whole-chain reads and 20% of such reads. A known alternative boundary within 6 nt raises the minimum to three. Candidates with a contiguous partial guide match, a 3′ end close to the next donor or a recurrent splice-like deletion are excluded from recovery. The optional BED contains all additional candidates, including those outside both tiers. `TC_recovery_` identifiers are based on the strand-specific junction signature. The zeros in the native count and model-count fields indicate that the chain has no assignment in the original catalog. Additional hypotheses require separate validation and quantification.

The extra route accepts a locally rare chain only when at least two exact reads have different end pairs. At least one read must match the 3′ end within 25 nt, at least one must match both ends within 50 nt, and each novel intron must have at least one clean flank observation. A novel intron is required. All new junctions must be canonical. Reject a splice-like deletion, an internal omission in the guide or raw paths, a local missing guide splice, a visible subchain, a 3′ end close to the next donor, a stronger shifted path or a stronger single parent. For multi-intron candidates the nearest alternative guide shift must exceed 6 nt. With one intron require a shift distance above 3 nt, at least four clean reads and a clean fraction ≥20%, two reads matching both ends, two starts, both exons ≥25 nt, novel share ≥25% and novel usage ≥1%.

## Model card for priority-v4

The new complete-guide model uses 176 depth-four trees to estimate a training target with equal parts J and P as defined below. The initial probability is 0.5. Training used XGBoost 3.2.0 with logistic loss, step size 0.075, minimum child weight 28, L2 penalty 8, 192 histogram bins and seed 20261219. Inputs include only the 74 discovery features. Domain weights are equal across LongBench, barcoded UHRR and HG002, SG-NEx, Quartet and Huh7. Materials, then libraries within each material, share the domain weight equally. The new fit uses 28 libraries and excludes HCT116, HEYA8, HAC duplicates, simulations, SIRV and human chromosomes 2, 5, 8, 11, 14, 17 and 20. All previous studies, including previous prospective panels, count as development. The new head was compared using whole-domain exclusions. The existing rc.3 models have their own training history. Secondary eligibility and error analyses use the historical panels as well. Those comparisons cannot establish independent performance.

### Inherited priority-v3 components

The frozen 128-tree priority-v2 predictor is retained as a prior. The rc.3 stage of each profile adds two 160-tree, depth-four ensembles. They use XGBoost 3.2.0 with logistic loss, initial probability 0.5, learning rate 0.075, minimum child weight 20, L2 penalty 8 and 192 histogram bins. The portable evaluator uses float32 values, strict less-than splits and float32 accumulation. Nodes are `[feature_index, value, left, right]` with index −1 for a leaf. The final tier score uses float64.

The priority model was selected for expected dual-assay hits among the first 1,000. Let P indicate at least two PacBio observations, J indicate P with at least two ONT cDNA observations and R indicate observed recurrence in another direct RNA library. In the incomplete task only masked reference chains qualify for P. Training targets may mix these indicators.

| Profile | Training mix | Priority target | Prior weight | Exact step | Review threshold | Core threshold |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| complete | dual | 0.5 J + 0.5 P | 0 | 0.25 | -5.5426812 | -4.7625875 |
| incomplete | mixed | 0.75 J + 0.25 P, halved on failed guide fragments | 0.25 | 0.0625 | -4.4807854 | -2.9502637 |

With prior weight `w` and step `b` the within-tier margin is `(1-w) × joint_margin + w × rc2_margin + b × floor(log2(1+exact_chain_reads))` before the weak-flank penalty. A zero step omits the explicit bonus. The trees can still use whole-chain support. The retention margin before that penalty is `0.75 × rc2_margin + 0.25 × confirmation_margin`. Use the TSV membership flags or exact stored thresholds instead of the rounded table values.

The dual training set uses seven LongBench lines and two UHRR SUP preparations with total project weights 2 to 1. The mixed training set adds five SG-NEx lines with a total weight equal to UHRR. Within each project, materials and then libraries per material have equal weight. The confirmation model uses the dual training set and target P. The rc.3 cross-validation folds kept out both a material and a chromosome group. The rc.3 protocol excluded seven human chromosomes (2, 5, 8, 11, 14, 17 and 20) from its fitting, selection and threshold calibration. The frozen predictor had already used five SG-NEx lines. All earlier panels are development data.

The rc.3 selection compared study-level dual-assay yield in LongBench, barcoded UHRR and HG002, and SG-NEx. Numeric calibration also checks earlier H1 mixtures, mouse, HEYA8 and GM12878 where evidence exists. The broad tier targets at least 95% retention of the same previously detected PacBio hits, including a check on low-count novel-intron chains. The core targets dual-assay retention. These are development targets. Check both the number of calls left for review and absolute detection on new samples. Neither tier establishes a biological truth set.

The [embedded models](../src/cluster/priority) require no external model files or network connection.
