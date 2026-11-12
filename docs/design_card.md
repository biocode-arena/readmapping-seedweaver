# Design card: seedweaver (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.488 | 0.514 |
| strobealign | 0.700 | 0.736 |
| minimap2 | 0.476 | 0.542 |
| snap-aligner | 0.498 | 0.472 |
| bwa-mem2 | 0.431 | 0.458 |
| lra | 0.469 | 0.375 |
| nextgenmap | 0.749 | 0.681 |
| dragmap | 0.616 | 0.625 |
| ngmlr | 0.726 | 0.681 |
| bowtie2 | 0.449 | 0.472 |

strobealign explains the largest share of this tool's components alone (0.736).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 5 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.282.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| candidate_selection | A missing or weak initial result triggers shorter or denser fixed-k reseeding; sparse long-read fallback appends new hits while retaining original anchors. | No family/method fits literally: repeat_seed_rescue requires a relaxed occurrence threshold, which these passes do not use; gap_reanchoring requires collecting seeds between anchors or in short chains and rebuilding the chain, rather than the described whole-read retry. |
| candidate_selection | Short-read candidate rejection combines direct packed Hamming distance with support relative to the best-supported candidate. | No family/method fits: embedding_hamming_prefilter requires randomized embeddings, whereas this is direct base comparison; relative_score_cutoff alone does not describe the conjunction because a low-support candidate survives if its Hamming count is good. |
| base_level_alignment | Long-read chain ends undergo banded anchored extension over bounded flanking windows, retaining the best positive endpoint without interior restarts. | No family/method fits literally: seed_extension requires score-drop stopping, which the extraction does not describe, while window_alignment requires no anchor constraint and gap_filling_between_anchors requires two bounding anchors. |
| alignment_selection | The mapper reports only the highest-scoring placement or accepted pair, merges nearby short-read placements, and breaks short-read or pair ties deterministically by coordinate or candidate index. | No family/method fits: deterministic best-only selection is neither random_tie_break nor all_hits_reporting, and nearby-placement merging does not mark overlapping read spans as secondary. |
| mapping_quality | When only one long-read candidate survives extension, MAPQ uses the selected-versus-other chain-score ratio, then caps confidence by aligned span, alignment score and chain seed coverage. | No family/method fits literally: chain_score_ratio_with_anchor_count requires anchor-count dependence and no alignment-score involvement, whereas this rule uses coverage and alignment-derived caps; it is not a margin between final alignment scores or a candidate posterior. |

Slots in which the mapping found no component: split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 236 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
