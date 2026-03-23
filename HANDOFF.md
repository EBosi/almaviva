# Handoff

## Stato

`almaviva` e' in uno stato usabile per:

- profiling reale di FASTQ/FASTQ.gz paired-end
- recommendation ed evaluation di trim/maxEE per DADA2
- output testo/JSON leggibile e stabile per `diagnose` e `recommend`

Branch corrente:

- `main`

Ultimo commit base:

- `73ff050 Implement DADA2 benchmarking workflow and add handoff`

Questo handoff descrive il perimetro `software-only`. Benchmark e manoscritto
sono stati rimossi dal perimetro pushabile di questa repo e verranno gestiti in
un repository separato.

## Moduli importanti

- [src/almaviva/qc.py](/home/bosi/almaviva/src/almaviva/qc.py)
  profiling reale, quality encoding, cycle stats
- [src/almaviva/scoring.py](/home/bosi/almaviva/src/almaviva/scoring.py)
  recommendation engine, evaluation, score breakdown
- [src/almaviva/reporting.py](/home/bosi/almaviva/src/almaviva/reporting.py)
  rendering testo/JSON
- [src/almaviva/cli.py](/home/bosi/almaviva/src/almaviva/cli.py)
  comandi `diagnose` e `recommend`

## Script tenuti nel perimetro software

- [scripts/normalize_modal_paired_fastq.py](/home/bosi/almaviva/scripts/normalize_modal_paired_fastq.py)
  tiene solo le coppie paired-end alla lunghezza modale, con scrittura atomica

## Directory locali ignorate

Queste directory sono considerate artefatti locali e non fanno parte della repo
pushabile:

- [benchmark_runs](/home/bosi/almaviva/benchmark_runs)
- [benchmark_external](/home/bosi/almaviva/benchmark_external)
- [benchmark_monitor](/home/bosi/almaviva/benchmark_monitor)
- [benchmark_supervisor](/home/bosi/almaviva/benchmark_supervisor)
- [manuscript](/home/bosi/almaviva/manuscript)
- [tests/sequences](/home/bosi/almaviva/tests/sequences)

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

Evaluation esplicita:

```bash
cd /home/bosi/almaviva
python -m almaviva.cli recommend \
  -i /path/to/fastq_dir \
  -a FORWARD_PRIMER \
  -A REVERSE_PRIMER \
  -l AMPLICON_LENGTH \
  --forward-trim 240 \
  --reverse-trim 190 \
  --forward-max-ee 2.0 \
  --reverse-max-ee 2.0
```

## Prossimi step consigliati

1. Stabilizzare il contract JSON per `diagnose` e `recommend`.
2. Pulire ulteriormente README e packaging per la prima versione pushabile.
3. Spostare benchmark e manoscritto in una repo dedicata.
