# Design card: triocons (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.505 | 0.406 |
| famsa | 0.462 | 0.406 |
| mafft | 0.754 | 0.781 |
| clustalo | 0.321 | 0.292 |
| kalign | 0.400 | 0.333 |

mafft explains the largest share of this tool's components alone (0.781).

## Outside the library

RUS is 0.188: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.167; counting them as unexplained gives 0.333.

The reference tools score 0.083 to 0.357 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.188, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| guide_tree | `guide_tree/agglomerative_clustering/neighbour_joining/unlisted` | published_in_field | MUSCLE implements neighbour joining beside UPGMA and prefers UPGMA because it scored slightly better (Edgar 2004); the method is from Saitou and Nei (1987). | aligner.cpp:469-469; aligner.cpp:473-473; aligner.cpp:422-422; aligner.cpp:424-424; aligner.cpp:426-426; aligner.cpp:428-428 |
| residue_scoring | `residue_scoring/profile_scores/log_expectation/unlisted` | published_in_field | MUSCLE implements a log-expectation score, a modified log-average profile function computed from VTML240 probabilities and observed column frequencies (Edgar 2004). | aligner.cpp:64-64; aligner.cpp:65-65; aligner.cpp:503-503; aligner.cpp:505-505; aligner.cpp:507-507; aligner.cpp:508-508; aligner.cpp:509-509 |
| alignment_algorithm | `alignment_algorithm/graph_alignment/sequence_to_graph_dp/unlisted` | published_in_field | Partial Order Alignment represents a multiple alignment as a graph that is aligned directly by pairwise dynamic programming, with no reduction to a profile, and was tested on multidomain SH2 proteins (Lee 2002, abstract). | aligner.cpp:513-513; aligner.cpp:514-514; aligner.cpp:518-518; aligner.cpp:215-215; aligner.cpp:216-216; aligner.cpp:223-223; aligner.cpp:520-520 |
| iterative_refinement | `iterative_refinement/model_reestimation/profile_model_realignment/unlisted` | published_in_field | In Clustal Omega a finished alignment is converted into an HMM that helps realign the input sequences (Sievers 2011). | aligner.cpp:492-492; aligner.cpp:494-494; aligner.cpp:524-524; aligner.cpp:525-525; aligner.cpp:536-536; aligner.cpp:575-575; aligner.cpp:576-576; aligner.cpp:577-577; aligner.cpp:578-578 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| guide_tree | The first default alternate-tree restart for N<=40 uses complete linkage, updating distances by the maximum of the child distances, when the time guard permits. | The agglomerative-clustering family fits, but no method fits complete linkage: maximum linkage is neither UPGMA averaging or minimum-average mixing, single linkage, neighbor joining, nor expected-accuracy linkage. An unlisted UPGMA variant would misstate the method. |
| sequence_weighting | Registration multiplies each neighbor's tree-derived weight by its original query-neighbor similarity before forming weighted occupancy and residue frequencies. | The additional query-dependent factor has no family or method that fits: it comes from pairwise similarity rather than guide-tree branches or alignment-column residue diversity. The underlying branch weights are mapped separately. |
| assembly_strategy | For small inputs, the code compares refined progressive alignments from the initial and two alternative trees and retains the single candidate with the best weighted library score. | No family or method fits best-candidate selection across complete alignments: alignment_ensemble requires retaining an ensemble and measuring agreement support, while alignment_consensus requires combining alignments into a library or voting on columns. The shared progressive construction is mapped separately. |

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 212 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
