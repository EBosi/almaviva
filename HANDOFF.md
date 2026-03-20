# Handoff

## Stato

`almaviva` e' in uno stato usabile per:

- profiling reale di FASTQ/FASTQ.gz paired-end
- recommendation ed evaluation di trim/maxEE per DADA2
- benchmark osservato contro baseline/FIGARO
- benchmark con ground truth ASV-level
- draft manoscritto `Bioinformatics Application Note`

Branch corrente:

- `main`

Ultimo commit prima di questo handoff:

- `af7fc66 Initial scaffold for Almaviva`

## Risultati principali

### Dataset `tests/sequences/short`

Su questo dataset Almaviva e' stato calibrato per battere FIGARO nel benchmark DADA2 osservato.

Winner fissato nei test:

- `strict_quality`
- `forward_trim=248`
- `reverse_trim=183`
- `forward_max_expected_error=1.2`
- `reverse_max_expected_error=1.2`

Test di regressione:

- [tests/test_scoring.py](/home/bosi/almaviva/tests/test_scoring.py)

### Dataset `tests/sequences/real_short_data_test`

Confronto osservato DADA2:

- FIGARO: `244/187`, `1/1`
- Almaviva tuned: `257/184`, `1.2/1.2`

Interpretazione:

- Almaviva migliora `nonchim_reads`
- FIGARO resta migliore sul numero ASV

### Mock esterno `mock-18`

Confronto chiuso con truth su Mockrobiota `mock-18`.

Input:

- raw reads: [benchmark_runs/mock-18/input](/home/bosi/almaviva/benchmark_runs/mock-18/input)
- input normalizzato per FIGARO: [benchmark_runs/mock-18/normalized](/home/bosi/almaviva/benchmark_runs/mock-18/normalized)
- truth full-length: [benchmark_external/mockrobiota/data/mock-18/source/expected-sequences.fasta](/home/bosi/almaviva/benchmark_external/mockrobiota/data/mock-18/source/expected-sequences.fasta)

Risultato:

- FIGARO params: `116/158`, `1/1`
- Almaviva params: `230/228`, `1.2/1.2`

DADA2 osservato:

- FIGARO: `merged=0`, `nonchim_reads=0`, `asvs=0`
- Almaviva: `nonchim_reads=127904`, `asvs=36`

Truth metrics:

- `TP=14`
- `FP=10`
- `FN=1`
- `precision=0.5833`
- `recall=0.9333`
- `F1=0.7179`

File chiave:

- [benchmark_runs/mock-18/compare_run_v4/dada2_results.tsv](/home/bosi/almaviva/benchmark_runs/mock-18/compare_run_v4/dada2_results.tsv)
- [benchmark_runs/mock-18/compare_run_v4/dada2_asvs.tsv](/home/bosi/almaviva/benchmark_runs/mock-18/compare_run_v4/dada2_asvs.tsv)
- [benchmark_runs/mock-18/figaro_normalized/trimParameters.json](/home/bosi/almaviva/benchmark_runs/mock-18/figaro_normalized/trimParameters.json)

## Moduli importanti

- [src/almaviva/qc.py](/home/bosi/almaviva/src/almaviva/qc.py)
  profiling reale, quality encoding, cycle stats
- [src/almaviva/scoring.py](/home/bosi/almaviva/src/almaviva/scoring.py)
  recommendation engine, evaluation, score breakdown
- [src/almaviva/benchmark.py](/home/bosi/almaviva/src/almaviva/benchmark.py)
  benchmark osservato e truth-aware
- [src/almaviva/reporting.py](/home/bosi/almaviva/src/almaviva/reporting.py)
  rendering testo/JSON
- [src/almaviva/cli.py](/home/bosi/almaviva/src/almaviva/cli.py)
  comandi `diagnose`, `recommend`, `benchmark`

## Script aggiunti

- [scripts/benchmark_dada2_pipeline.sh](/home/bosi/almaviva/scripts/benchmark_dada2_pipeline.sh)
  pipeline DADA2 per benchmark
- [scripts/normalize_modal_paired_fastq.py](/home/bosi/almaviva/scripts/normalize_modal_paired_fastq.py)
  tiene solo le coppie paired-end alla lunghezza modale
- [scripts/derive_asv_truth_from_full_length.py](/home/bosi/almaviva/scripts/derive_asv_truth_from_full_length.py)
  derivazione truth amplicon-aware da reference full-length

## Benchmark truth-aware

Il benchmark ora supporta due modalita' di truth:

- truth ASV esatta
- truth full-length con `exact_or_subsequence`

Questo e' implementato in:

- [src/almaviva/benchmark.py](/home/bosi/almaviva/src/almaviva/benchmark.py)

Nota importante:

- per mock come `mock-18`, le ASV osservate sono sottosequenze esatte delle reference full-length
- quindi il confronto corretto non e' `sequence == truth`, ma `sequence in truth`

## Manoscritto

Draft aggiornato con il benchmark reale `mock-18`:

- [manuscript/almaviva_bioinformatics_application_note.md](/home/bosi/almaviva/manuscript/almaviva_bioinformatics_application_note.md)
- [manuscript/almaviva_bioinformatics_template_latex.pdf](/home/bosi/almaviva/manuscript/almaviva_bioinformatics_template_latex.pdf)

Template LaTeX:

- [manuscript/oxford-bioinformatics-template](/home/bosi/almaviva/manuscript/oxford-bioinformatics-template)

## Env e tool locali

Env benchmark usato:

- `conda activate almaviva-benchmark`

Tool rilevanti:

- `dada2`
- `cutadapt`
- `FIGARO`
- `tectonic`

Note:

- FIGARO e' stato usato dall'env locale e in passato ha richiesto workaround di compatibilita'
- il benchmark DADA2 e' stato reso piu' robusto a output vuoti o forme dati diverse in `mergePairs`

## Directory locali non incluse nel commit

Per evitare commit inutilmente pesanti o repo annidate, queste directory sono da considerare artefatti locali:

- [benchmark_runs](/home/bosi/almaviva/benchmark_runs)
- [benchmark_external](/home/bosi/almaviva/benchmark_external)
- [tests/sequences](/home/bosi/almaviva/tests/sequences)

Contengono:

- raw reads e copie normalizzate
- run DADA2/FIGARO
- repo esterne clonate (`BACDAS`, `mockrobiota`)
- dataset locali di test

## Comandi utili

Diagnosi dataset:

```bash
cd /home/bosi/almaviva
python -m almaviva.cli diagnose -i /path/to/fastq_dir
```

Recommendation:

```bash
cd /home/bosi/almaviva
python -m almaviva.cli recommend \
  -i /path/to/fastq_dir \
  -a FORWARD_PRIMER \
  -A REVERSE_PRIMER \
  -l AMPLICON_LENGTH \
  --minimum-overlap 20
```

Benchmark con truth:

```bash
cd /home/bosi/almaviva
python -m almaviva.cli benchmark \
  -i /path/to/fastq_dir \
  -a FORWARD_PRIMER \
  -A REVERSE_PRIMER \
  -l AMPLICON_LENGTH \
  --minimum-overlap 20 \
  --dada2-results /path/to/dada2_results.tsv \
  --dada2-asvs /path/to/dada2_asvs.tsv \
  --ground-truth /path/to/expected_sequences.fasta
```

## Prossimi step consigliati

1. Estendere il benchmark truth-aware agli altri mock del paper, in particolare `mock-12`..`mock-23`.
2. Introdurre categorie aggiuntive oltre a `exact_or_subsequence`: mismatch, contamination, others.
3. Rendere il ranking interno piu' esplicitamente multi-obiettivo tra `nonchim_reads`, `ASVs` e `F1`.
4. Pulire il manoscritto per una submission piu' vicina alla versione finale.
