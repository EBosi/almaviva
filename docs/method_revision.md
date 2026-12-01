# Method revision: metrics v2 and empirical retention

Branch: `method/empirical-retention-and-metrics`.
This is an incremental method change, not a frozen or biologically validated release.
The pre-change working tree (including uncommitted development) was copied to
`../review/2026-10-22/baseline`, with hashes and a patch of pre-existing tracked changes.

## Truth metrics v2

`almaviva.truth.evaluate_truth` is the tested metrics implementation used by
`scripts/mock_truth_metrics.py`. Input truth must describe expected **amplicons**,
not full-length genes when observed sequences cover only part of them.

- Exact matching is the default. Sequences are case-normalized and equivalent
  reverse complements are collapsed. Expected abundances of indistinguishable
  references are summed, with source IDs retained in a JSON list in the table.
- Expected rows with zero abundance are not expected presences; zero-count observed
  rows are not observed ASVs. Duplicate reference IDs, invalid DNA strings, negative
  or nonfinite abundances and truth without positive mass are rejected.
- Distinct observed sequences are counted once, summing duplicate-row abundance.
- Composition includes expected and unmatched observed features on their union.
  Both nonempty communities sum to one. An empty observation is a zero vector:
  L1=1 and Bray-Curtis=1, with `observed_empty=True`. Undefined Pearson correlation
  is missing (`None` in Python, blank in TSV), not a correlation of zero.
- TP/FN count distinguishable expected amplicons. FP counts unmatched distinct
  observed sequences. `observed_true_asvs` counts distinct assigned observations.
- Diagnostic `exact_or_subsequence` matching gives exact hits precedence. Ambiguous
  nonexact hits are reported as ambiguous extras, not assigned greedily. Its
  `over_splitting` counts excess assigned observations per recovered truth group;
  it is not evidence that those sequences are biologically spurious.
- MAE is over the union of supports, whose size can differ across runs. Report L1
  and Bray-Curtis as primary composition distances rather than comparing MAE alone.

The CLI records version, match mode, composition scope, parameter key and input
SHA256 hashes. It refuses to replace existing metrics outputs. Historical tables
are not recomputed or silently upgraded. Exact and subsequence results, and old
and v2 metrics, must not be pooled in a single comparison without explicit labels.

## Empirical paired retention v1

The estimator counts sampled read pairs passing both directional filters. Cumulative
expected errors are precomputed per read, and candidate results are cached.
Its supported contract is explicit:

| Setting | Supported value |
|---|---|
| Input | paired, primers already removed, matching read IDs/order |
| Quality encoding | explicit Phred33 or Phred64 |
| truncLen | positive integer, coordinates on supplied trimmed reads |
| trimLeft / trimRight | 0 / 0 |
| truncQ | 2 |
| maxN | 0 (also rejects other non-ACGT symbols in retained sequence) |
| minLen | 20 |
| PhiX / low-complexity removal | disabled in the estimator |

This estimates **filter survival only**. It does not predict denoising, merging,
chimera removal, PhiX removal or community recovery. The legacy benchmark runner
enables PhiX removal, so its full filtering output is not automatically identical.

`head` reads at most N pairs per file pair; it does not verify the unvisited suffix.
`reservoir` traverses each whole file pair and samples N uniformly with a fixed seed,
checking pair IDs/counts across the traversal. It uses bounded sample storage but
requires a full input read. Diagnostics include sampled and scanned counts, seed,
per-file-pair retention and contract. Overall retention pools the sampled pairs;
it is **not** a depth-weighted estimate for the full dataset. Lane/file pairs are
reported separately, not silently combined as biological replicates.

## Comparing modes

Legacy remains the default baseline during development. Enable the new model with:

```bash
PYTHONPATH=src python -m almaviva.cli recommend \
  -i /path/to/primer_trimmed_fastqs \
  --primers-already-trimmed --quality-encoding phred33 \
  --quality-profile-type aviti \
  --retention-model empirical --sample-pairs 2000 \
  --pair-sampling reservoir --sampling-seed 42 \
  --amplicon-length INSERT_LENGTH --no-plot-report --json
```

Replace `INSERT_LENGTH` with the primer-exclusive insert length and set the quality
profile to match the actual platform. For a baseline comparison use
`--retention-model legacy` with otherwise identical assay/input settings.

Empirical retention is used in explicit parameter evaluation, local refinement and
final candidate ranking. In empirical mode both retention output fields represent
the measured sample fraction, without the legacy maxEE/overlap correction; merge
risk is still scored separately. Zero empirical retention yields an unsafe verdict.
Other score terms, regime choices and candidate-family bonuses remain heuristic.
The CLI QC curves still use their original prefix sampling; only the retention
estimator uses the selected head/reservoir strategy in this revision.

## Validation and remaining work

Tests cover analytical truth examples, order invariance, ambiguous matches, invalid
abundances, extra mass, empty observations, CLI provenance and overwrite prevention.
Retention tests cover correlated forward/reverse failures, monotonicity in maxEE,
encoding and pair-ID checks, reservoir reproducibility and CLI integration.

An optional integration test compares 12 configurations on 64 synthetic pairs to
installed DADA2 `filterAndTrim` with the same contract. It passed against DADA2
1.30.0. This is boundary-case verification, not evidence of biological superiority
or universal compatibility with all DADA2 releases and parameter options.

Next: assay/overlap contract, per-sample aggregation and robust selection, removal
or calibration of heuristic biological bonuses, independent benchmark and ablations.
No new mock is used for parameter tuning in this increment.

## Admissibility and overlap coordinates

The CLI now separates a candidate's numerical score from its admissibility:

- `eligible`: passes the implemented structural and overlap checks;
- `unverified`: no known exclusion, but paired overlap cannot be evaluated;
- `ineligible`: insufficient overlap, trim beyond the observed maximum length,
  input-profile errors, or zero retained sampled pairs in empirical mode.

An eligible candidate is not a guarantee of successful DADA2 inference or biological
accuracy. Head sampling can miss longer reads or rare passing pairs: exclusions
based on the sample describe that sample, not a proof about the complete dataset.

JSON includes a `selection` object with `status`, `selected_mode`, and counts.
`selected_mode` is null when there is no eligible candidate. Status distinguishes
`unverified` from `no_admissible_candidate`. The `recommendations` array retains
all candidates for diagnosis, sorted by eligibility then score. **Consumers must
read `selection` rather than automatically executing the first array element.**
Text and PDF reports expose selection and candidate eligibility as well.

Unknown overlap is now JSON null (not zero) and its margin is null. Invalid numeric
arguments (nonpositive truncation/overlap/amplicon lengths, negative or nonfinite
maxEE) are rejected. maxEE=0 remains a valid, usually stringent threshold. Supplying
only maxEE now requests explicit evaluation and fails if its required lengths are
missing, rather than silently ignoring the supplied threshold.

`--amplicon-length` uses the coordinates of the actual supplied FASTQs by default
(`--amplicon-length-basis input`). For primer-trimmed FASTQs this is the insert
length. If a supplied reference length includes primers, use:

```bash
--primers-already-trimmed --amplicon-length-basis primer-inclusive \
--forward-primer FORWARD_SEQUENCE --reverse-primer REVERSE_SEQUENCE \
--amplicon-length NOMINAL_LENGTH --amplicon-length-max UPPER_LENGTH
```

Both primer lengths are subtracted once from nominal and upper lengths when
primers are already trimmed; the conversion is recorded in the assay JSON. For
untrimmed input, primer-inclusive lengths are left unchanged. This operation only
converts length metadata; it does not trim FASTQs or infer adapters/primer positions.
The provided primer strings must be the locus-specific sequences whose lengths
are included in the supplied length, not adapter-bearing library oligos.

`--amplicon-length-max` is optional and must be at least the nominal length.
When provided, generation, refinement, evaluation and overlap plots all use that
upper bound. This is a conservative geometric check, not an inferred distribution
of amplicon lengths or a quantitative probability of merge. Omitting it retains
single-length behavior. The same assay arguments are available to `diagnose`.
Specifying a marker alone now preserves that marker even without primers/lengths.

All signed contributions to evaluation and final candidate scores are exposed in
`score_components`, including heuristic community and candidate-family adjustments.
Their sum reconstructs the reported score. These terms are now auditable but have
not been calibrated or removed in this increment. The family adjustment respects
the requested minimum overlap instead of a hardcoded 20-base threshold.

The historical baseline snapshot predates these checks. `--retention-model legacy`
preserves the legacy retention formula, not every historical validation bug.

## Empirical Pareto search v1 (experimental)

`--search-mode empirical-pareto --retention-model empirical` activates an independent
candidate generator and selection policy. Legacy search remains the default for
controlled comparisons. This mode requires paired primer-trimmed reads, explicit
encoding and an assay length; it does not use expected taxa, mock composition,
platform-specific score bonuses or historical candidate families.

The search builds a coarse grid of directional truncation lengths (default step
25 bp) and independent maxEE values (default 0.05, 0.1, 0.5, 1, 2, 4). Endpoints
and exact minimum-overlap boundary combinations are included. It then refines up
to three promising seeds with distinct trim pairs, using offsets -5/0/+5 and directional maxEE factors
0.8/1/1.2. This is a bounded search, not proof of a global optimum. A coarse grid
exceeding `--max-evaluations` (default 5000) fails explicitly; refinement exceeding
the remaining budget is skipped and reported. Short inserts with long reads may
require a larger `--trim-step` to fit the budget.

Candidates must satisfy overlap and retain at least one sampled pair in every
non-control sample. `--min-sample-retention` can additionally impose an explicit
fractional floor (default zero, with strict exclusion of complete sample loss).
These constraints apply to the sampled reads, not guaranteed population retention.

Three objectives define the Pareto frontier:

1. maximize worst-sample retention;
2. maximize the unweighted mean of sample retentions;
3. minimize the unweighted mean, across samples, of expected errors per retained base.

Error is calculated from Q scores of jointly retained pairs. It is not a measured
error rate or proof that quality calibration is equivalent across technologies.
Overlap is an admissibility constraint; it breaks final ties but contributes no
continuous score bonus in this mode.

Selection among frontier candidates uses a declared policy. Keep candidates within
`--retention-tolerance` of the best worst-sample retention, then within that tolerance
of the best mean retention in the first shortlist. Prefer the smallest mean retained
base error; break ties by mean retention, overlap, and the parameter tuple. The default
tolerance is **0.02 absolute fraction (two percentage points)**. It is a policy
choice requiring sensitivity analysis, not a confidence interval or calibrated
biological constant. Repeated-subsample stability testing is still outstanding.

The remaining frontier is ordered deterministically for review. Up to
`--max-candidates` (default 10) are returned, always including the selected candidate;
search metadata records the full evaluated, admissible and frontier counts.
`score` is **negative ordinal policy rank**, with -1 first. It must not be compared
numerically with legacy heuristic scores. Explicit user-parameter scoring remains
available under legacy search and cannot currently be mixed with this search mode.

### Samples, lanes and controls

Without a map, each input file pair is one ranking unit and **all pairs are included**,
including any negative controls present. Metadata says `sample_unit=file_pair`.
For real benchmarking, supply `--sample-map samples.tsv` with full exact coverage:

```text
file_pair	sample_id	role
Mock1_L001_R?_001.fastq.gz	Mock1	sample
Mock1_L002_R?_001.fastq.gz	Mock1	sample
NegCtrl_L001_R?_001.fastq.gz	NegCtrl	control
```

Keys match filenames with only the R1/R2 digit replaced by `?` and appear in
retention diagnostics. File pairs assigned to one sample pool their sampled counts;
samples then receive equal weight. This is not full-depth weighting across lanes.
Control files remain in QC/retention diagnostics but do not influence search bounds,
objective values or selection. Controls are never identified/excluded silently by
name. Duplicate keys, missing/extra files and conflicting roles are rejected.

In this mode the recommendation's two retention fields contain the macro mean
across non-control samples. Nested retention diagnostics also retain the pooled
fraction across all sampled file pairs, including controls. The aggregation label
and `robustness.samples` make the distinction explicit.

Example, using an actual confirmed insert length:

```bash
PYTHONPATH=src python -m almaviva.cli recommend \
  -i /path/to/primer_trimmed_fastqs --primers-already-trimmed \
  --quality-encoding phred33 --amplicon-length INSERT_LENGTH \
  --search-mode empirical-pareto --retention-model empirical \
  --sample-map samples.tsv --pair-sampling reservoir --sampling-seed 42 \
  --retention-tolerance 0.02 --no-plot-report --json
```

The new tests exercise Pareto dominance/tradeoffs, sensitivity to the declared
tolerance, protection against sacrificing one sample for a better overall mean,
lane grouping, control exclusion, asymmetric EE thresholds, impossible geometry,
search budgets and CLI serialization. No gain in biological reconstruction is
claimed until independent benchmark and ablation results are available.

Run a reproducible synthetic multi-sample smoke example with:

```bash
PYTHONPATH=src python scripts/smoke_empirical_search.py --output /tmp/search_smoke.json
```

It generates three temporary file pairs (200 paired reads each), runs the search,
and saves configuration, counts and recommendations. These are synthetic software
checks, not mock-community results or performance evidence for the manuscript.
