# Almaviva: explainable parameter recommendation for DADA2 amplicon denoising

**[Author 1]**, **[Author 2]**, **[Author 3]**

[Affiliation 1]  
[Affiliation 2]

*To whom correspondence should be addressed.*  
Associate Editor: [To be assigned]

## Abstract

**Summary:** Almaviva is a command-line method for explainable recommendation and evaluation of DADA2 trimming and expected-error parameters on paired-end amplicon data. It profiles FASTQ quality decay directly, ranks candidate settings using transparent overlap, retention and error-pressure terms, and includes an end-to-end benchmark mode to compare observed DADA2 outcomes against alternative approaches such as FIGARO using both read-count and ground-truth-aware metrics.

**Availability and implementation:** Almaviva is implemented in Python and distributed as open-source software for Linux and macOS. Source code, documentation and benchmark scripts are available at **[GitHub URL to be inserted before submission]**.

**Contact:** **[corresponding.author@email]**

**Supplementary information:** Supplementary data are available at *Bioinformatics* online.

## 1 Introduction

Amplicon denoising pipelines remain sensitive to preprocessing choices. In DADA2, truncation length and maximum expected error (maxEE) determine how many reads survive filtering, how well paired reads merge and, ultimately, how many non-chimeric ASVs are recovered. These decisions are typically dataset-specific because read quality decay differs across instruments, runs, assays and laboratories. In practice, many analyses still depend on manual inspection of quality plots followed by repeated parameter sweeps, whereas automated tools often provide limited visibility into why a given configuration was selected.

This creates two practical problems. First, reproducibility suffers when trimming choices are adjusted interactively without an explicit decision model. Second, optimization targets are frequently mixed together: parameters that maximize overlap may be too permissive for denoising, whereas highly conservative thresholds may discard useful reads without measurable downstream benefit. A tool intended for routine preprocessing therefore needs to be both operationally simple and scientifically inspectable.

Almaviva was developed to address this gap for DADA2-oriented amplicon workflows. The software profiles raw FASTQ or FASTQ.GZ inputs, summarizes read-length and quality-decay structure, recommends parameter sets with explicit diagnostics, and evaluates user-specified settings before denoising is launched. Importantly, Almaviva also includes a benchmark mode that runs DADA2 end-to-end on candidate parameter sets so that internal recommendations can be judged against observed downstream results rather than against surrogate scores alone.

## 2 Features and methods

Almaviva is implemented as a lightweight command-line application organized around three operations: `diagnose`, `recommend` and `benchmark`. The `diagnose` command inspects a directory of FASTQ files, identifies paired-end structure, summarizes sample naming, infers read lengths, and estimates quality encoding and per-cycle quality profiles. For each direction, Almaviva reports aggregate mean quality, tail quality and cycle-wise statistics including a conservative lower-quality profile based on the 25th percentile across sampled reads.

The recommendation engine uses these observed profiles to define candidate truncation lengths for forward and reverse reads. Rather than relying only on mean quality, Almaviva detects quality decay from conservative per-cycle summaries and proposes multiple operating modes representing different trade-offs between stringency and sequence retention. For paired-end data, candidate settings are constrained by the expected overlap computed from the observed read lengths and the user-provided amplicon length. Each recommendation is accompanied by interpretable diagnostics, including estimated overlap, overlap margin above the minimum requirement, effective retention, conservative expected-error proxies and a decomposed score showing the contributions of retention, overlap bonus and error penalty.

The `evaluate` pathway exposed through `recommend` accepts user-defined trim and maxEE values and returns the same diagnostics without generating new suggestions. This is useful when investigators want to test manual settings or compare an external tool recommendation with Almaviva’s internal ranking before committing to a denoising run.

To connect recommendation quality to biological output, Almaviva provides a benchmark workflow that executes primer handling, `filterAndTrim`, error learning, denoising, merging and chimera removal in DADA2 for each candidate parameter set. This produces a structured table containing input reads, filtered reads, denoised reads, merged reads, non-chimeric reads and ASV counts, allowing direct comparison between Almaviva, manual settings and external tools such as FIGARO. The benchmark script supports both primer removal by `cutadapt` and fixed left trimming through DADA2-compatible primer lengths, enabling users to match local preprocessing policies.

For mock communities with sequence-level truth, Almaviva also evaluates observed ASVs against the expected references. When the truth is represented as full-length 16S sequences rather than the exact amplicon fragment, Almaviva performs exact-or-subsequence matching so that a recovered ASV is counted as a true positive if it is an exact subsequence of one of the expected full-length references. This makes it possible to compute TP, FP, FN, precision, recall and F1 directly from DADA2 outputs while preserving compatibility with external benchmark repositories such as Mockrobiota.

## 3 Results

We first evaluated Almaviva on a paired-end 16S rRNA gene dataset comprising two samples sequenced at 2x301 bp with an amplicon length of 372 bp. Almaviva identified complete read pairing, a Phred+33 quality encoding and a markedly steeper quality decline in reverse reads than in forward reads. On this assay, Almaviva and FIGARO produced broadly similar DADA2 outcomes, indicating that the strict-quality calibration should remain adjustable on long-read datasets.

We then benchmarked Almaviva against FIGARO on an external truth-annotated mock community, Mockrobiota `mock-18`, which contains 15 expected 16S V4 references sequenced on Illumina MiSeq. Because the raw files contained a minority of shorter read pairs that FIGARO rejected, we added a neutral preprocessing step that retained only read pairs at the modal observed length, preserving 156,731 of 169,516 pairs for both methods. On this normalized input, FIGARO selected 116 bp forward and 158 bp reverse with maxEE 1/1, whereas Almaviva selected 230 bp forward and 228 bp reverse with maxEE 1.2/1.2.

Under DADA2 with fixed left trimming, the FIGARO configuration produced no valid merged sequence table and therefore recovered 0 non-chimeric reads and 0 ASVs. In contrast, the Almaviva configuration recovered 127,904 non-chimeric reads and 36 ASVs. Against the 15 expected full-length references, Almaviva achieved TP = 14, FP = 10 and FN = 1, corresponding to precision 0.583, recall 0.933 and F1 0.718. The residual excess ASVs reflected over-splitting rather than missed recovery, as only one expected reference was not detected.

These results show that Almaviva is best viewed not just as a recommender but as an auditable optimization layer for DADA2. Internal scores remain inspectable, and benchmark mode makes it possible to revise heuristics against observed downstream results and, when available, against sequence-level truth.

## 4 Discussion

Almaviva contributes three practical elements to amplicon preprocessing. First, it makes parameter selection explicit by showing how overlap, retention and quality penalties contribute to each recommendation. Second, it separates recommendation from evaluation, enabling users to compare manual, inherited or third-party settings within the same diagnostic framework. Third, it embeds downstream benchmarking directly into the software so that optimization can be aligned with DADA2 outputs instead of relying only on abstract quality summaries.

The present version has three main limitations. First, it has been benchmarked only on a small number of datasets, and broader validation across additional mock communities is still needed. Second, its current strict recommendation mode can still over-penalize reverse reads in some long-read assays, as seen in the 2x301 bp comparison. Third, truth matching against full-length references currently relies on exact subsequence containment, which is appropriate for ASV-level recovery but should be extended with explicit mismatch and contamination categories to mirror larger benchmarking studies more closely. In addition, platform-specific quality models for standard Illumina, binned Illumina and AVITI data are under development and are expected to improve cross-run portability.

Despite these limitations, Almaviva already provides a useful and transparent framework for DADA2 parameter selection. Its current performance is competitive on representative 16S data and, on the external `mock-18` benchmark, substantially outperformed FIGARO under the tested conditions while recovering 14 of 15 expected references. This makes Almaviva well suited for laboratories that need auditable preprocessing choices and for developers who want to optimize recommendation models against real denoising results.

## Funding

[Funding statement to be inserted.]

## Acknowledgements

During manuscript preparation, AI-based language assistance was used for drafting and editing. The authors reviewed, edited and take full responsibility for the final content.

## Conflict of Interest

None declared.

## References

1. Callahan BJ, McMurdie PJ, Rosen MJ, Han AW, Johnson AJA, Holmes SP. DADA2: high-resolution sample inference from Illumina amplicon data. *Nat Methods*. 2016;13:581-583.
2. Callahan BJ, Sankaran K, Fukuyama JA, McMurdie PJ, Holmes SP. Bioconductor workflow for microbiome data analysis: from raw reads to community analyses. *F1000Res*. 2016;5:1492.
3. ZymoBIOMICS Community Standard and real-world microbiome benchmarking studies can be cited here if used in the final version.
4. FIGARO reference to be inserted in final bibliography before submission.
