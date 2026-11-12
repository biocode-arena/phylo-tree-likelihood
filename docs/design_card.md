# Design card: tree-likelihood (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.417 | 0.733 |
| raxml-ng-fast | 0.369 | 0.467 |
| veryfasttree | 0.417 | 0.733 |
| iqtree-fast | 0.571 | 0.800 |
| veryfasttree-cuda | 0.417 | 0.733 |

iqtree-fast explains the largest share of this tool's components alone (0.800).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 5 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.429.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| substitution_model | On protein refinement paths, all off-diagonal exchangeabilities are equal and Q_ij is proportional to the empirical stationary frequency of state j. | No family/method fits this protein model: empirical_amino_acid_matrix requires a matrix with its own frequencies estimated beforehand from many alignments, whereas this code uses equal exchangeabilities and frequencies from the current alignment; nucleotide methods have four states. |
| rate_heterogeneity | Every scored pattern is evaluated at each of four fixed normalized rates, with category log scores summed directly and no fitted distribution, category weights, or per-site category assignment. | No family/method fits: discrete_gamma requires a gamma distribution, including fitted shape and gamma probabilities for fixed_rate_grid; free_rate requires free rates and weights; per_site_rate_categories assigns one rate to each site. A fixed grid alone does not satisfy any of these methods. |
| likelihood_evaluation | The code computes a pruning-style conditional recursion, reuses the last incident edge's transition matrix for all children of a node, and sums category log scores over full patterns or sampled columns rather than computing a rate-mixture log likelihood. | No family/method fits the actual overall objective: exact_evaluation requires the full likelihood for the given branches and parameters, which the matrix reuse and category-log summation do not compute; the sole substitute_objective method is minimum_evolution, not this arithmetic score. Sparse-difference likelihood also does not fit. The separate mapped local_move_scoring component captures only fixed-length NNI candidate evaluation. |
| likelihood_evaluation | The default leaf-SPR screen counts empty child-state-set intersections at nonroot internal nodes on sampled patterns, omitting root changes and pattern multiplicities. | No family/method fits this substitute scoring objective: the codebook has no parsimony-scoring method in likelihood_evaluation and minimum_evolution ranks total branch length. This is a screening score, not a parsimony starting-tree construction. Its role in choosing SPR candidates is described in the topology-search component. |
| parameter_optimisation | The code optimizes one branch at a time by testing a finite set of multiplicative length changes and retaining improvements, with fixed passes around topology search and a restricted edge subset for large inputs. | No family/method fits these discrete coordinate trials: they use neither derivatives for Newton-Raphson nor a bracketed continuous Brent search, and do not jointly optimize parameters. The schedule is not alternating_rounds, which requires alternating branch-length and model-parameter optimization until a score-gain threshold is met. |

Slots in which the mapping found no component: rate_heterogeneity, parameter_optimisation, model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 157 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
