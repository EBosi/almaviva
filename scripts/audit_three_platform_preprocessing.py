#!/usr/bin/env python3
"""Summarize completed preprocessing and audit provisional manufacturer references."""
import csv
import hashlib
import json
from pathlib import Path
import zipfile

from build_amplicon_truth import regex_for, reverse_complement


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    root = Path(__file__).resolve().parents[2] / "analyses/three_platform_mock"
    run = root / "preprocess_v1"
    provenance = json.loads((run / "provenance.json").read_text())
    assert provenance["status"] == "complete"
    yields = rows(run / "preprocessing_summary.tsv")
    assert len(yields) == 18
    for row in yields:
        assert int(row["raw_pairs"]) == sum(int(row[key]) for key in (
            "primer_trimmed_pairs", "untrimmed_pairs", "too_short_pairs"))
    residuals = rows(run / "residual_primer_audit.tsv")
    assert len(residuals) == 36
    raw_manifest = {row["path"]: row for row in rows(root / "metadata/raw_manifest.tsv")}
    stats = rows(run / "raw_stats.tsv")
    assert len(stats) == 36
    checksums = rows(run / "input_checksums.tsv")
    assert len(checksums) == 36
    assert all(row["delivery_md5"] == "matched" for row in checksums if row["technology"] == "AVITI")
    summary = []
    for tech in ("AVITI", "MiSeq", "NextSeq"):
        selected = [row for row in yields if row["technology"] == tech and row["role"] == "sample"]
        raw = sum(int(row["raw_pairs"]) for row in selected)
        kept = sum(int(row["primer_trimmed_pairs"]) for row in selected)
        control = next(row for row in yields if row["technology"] == tech and row["role"] == "control")
        item = dict(technology=tech, raw_mock_pairs=raw, trimmed_mock_pairs=kept,
                    pooled_retention=kept/raw, control_raw_pairs=int(control["raw_pairs"]),
                    control_trimmed_pairs=int(control["primer_trimmed_pairs"]))
        for direction in ("1", "2"):
            subset = [row for row in stats if raw_manifest[row["file"]]["technology"] == tech
                      and raw_manifest[row["file"]]["role"] == "sample"
                      and raw_manifest[row["file"]]["direction"] == direction]
            values = [float(row["Q30(%)"]) for row in subset]
            item[f"raw_R{direction}_Q30_percent_range"] = [min(values), max(values)]
        summary.append(item)
    (root / "qc_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    fastqc_rows = []
    for stage in ("raw", "trimmed"):
        archives = sorted((run / f"fastqc_{stage}").glob("*/*.zip"))
        assert len(archives) == 36
        for path in archives:
            with zipfile.ZipFile(path) as source:
                name = next(name for name in source.namelist() if name.endswith("/summary.txt"))
                for line in source.read(name).decode().splitlines():
                    status, module, filename = line.split("\t")
                    fastqc_rows.append(dict(stage=stage, technology=path.parent.name,
                                            file=filename, module=module, status=status))
    with (root / "fastqc_modules.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fastqc_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(fastqc_rows)

    # These reference-derived coordinates are provisional until the lot is known.
    archive = root / "references/ZymoBIOMICS.STD.refseq.v3.zip"
    config = json.loads((root / "metadata/experiment.json").read_text())
    forward = config["preprocessing_decision"]["forward"]
    reverse = config["preprocessing_decision"]["reverse"]
    rf, rr = regex_for(forward), regex_for(reverse_complement(reverse))
    reference_rows = []
    with zipfile.ZipFile(archive) as source:
        for name in sorted(source.namelist()):
            if "/ssrRNAs/" not in name or "_16S_" not in name:
                continue
            text = source.read(name).decode()
            for record in text.split(">")[1:]:
                header, *sequence_lines = record.splitlines()
                sequence = "".join(sequence_lines).upper()
                matches = []
                for orientation, oriented in (("+", sequence), ("-", reverse_complement(sequence))):
                    for f in rf.finditer(oriented):
                        for r in rr.finditer(oriented):
                            if f.end() < r.start():
                                matches.append((orientation, oriented[f.end():r.start()]))
                if len(matches) != 1:
                    raise ValueError(f"Expected one amplicon for {name}:{header}; got {len(matches)}")
                orientation, insert = matches[0]
                reference_rows.append(dict(source=name, feature_id=header, orientation=orientation,
                                           insert_length=len(insert), sequence=insert))
    target = root / "references/provisional_v3_amplicons.tsv"
    with target.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(reference_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(reference_rows)
    lengths = sorted(set(row["insert_length"] for row in reference_rows))
    refmeta = dict(status="provisional: mock lot not confirmed; not validated truth",
                   source_url="https://zymo-files.s3.amazonaws.com/BioPool/ZymoBIOMICS.STD.refseq.v3.zip",
                   archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
                   forward_primer=forward, reverse_primer=reverse,
                   primer_exclusive_lengths=lengths, gene_copies=len(reference_rows),
                   distinct_amplicons=len(set(row["sequence"] for row in reference_rows)))
    (root / "references/provisional_v3_provenance.json").write_text(json.dumps(refmeta, indent=2) + "\n")
    text = ["# QC e preprocessing della mock sulle tre piattaforme", "",
            "Run completato: `preprocess_v1`. Cinque repliche della stessa mock e un controllo acqua per piattaforma; stesso laboratorio di preparazione. L'identità delle singole librerie fra piattaforme e il lotto della mock restano da confermare.", "",
            "## Risultati", "",
            "| Piattaforma | Coppie mock originali | Dopo primer trimming | Resa aggregata | Q30 R1, intervallo % | Q30 R2, intervallo % | Acqua, prima → dopo |",
            "|---|---:|---:|---:|---|---|---:|"]
    for item in summary:
        q1 = "–".join(f"{v:.2f}" for v in item["raw_R1_Q30_percent_range"])
        q2 = "–".join(f"{v:.2f}" for v in item["raw_R2_Q30_percent_range"])
        text.append(f"| {item['technology']} | {item['raw_mock_pairs']:,} | {item['trimmed_mock_pairs']:,} | {100*item['pooled_retention']:.2f}% | {q1} | {q2} | {item['control_raw_pairs']} → {item['control_trimmed_pairs']} |")
    residual_reads = sum(int(row["sampled_reads"]) for row in residuals)
    residual_hits = sum(int(row["residual_exact_primer_prefix"]) for row in residuals)
    text += ["", "Le percentuali Q30 provengono dai FASTQ completi e sono qualità dichiarate dallo strumento: non dimostrano differenze nell'errore reale o nell'accuratezza biologica. Le rese aggregano le cinque mock; i controlli sono separati. I controlli non sono usati per scegliere i parametri. La loro contaminazione potrà essere valutata solo dopo inferenza e confronto delle sequenze.", "",
             "## Tracciabilità e metodo", "",
             "- Originali preservati; SHA256 e MD5 registrati per tutti i 36 FASTQ. Tutti i 12 MD5 FASTQ AVITI corrispondono alla consegna.",
             "- FastQC 0.12.1 prima e dopo il trimming; statistiche complete SeqKit 2.3.0. Le segnalazioni FastQC di duplicazione/composizione vanno interpretate considerando che si tratta di ampliconi.",
             "- FastQC segnala qualità per base insufficiente nei sei R2 MiSeq, prima e dopo la sola rimozione dei primer: sarà gestita dalla selezione dei parametri di filtraggio. Il modulo Adapter Content passa in tutti i 36 file post-trimming; prima falliva nei due file del controllo NextSeq. Persistono segnalazioni di qualità per tile (20 FAIL, 9 WARN post-trimming), che restano documentate in `fastqc_modules.tsv` e non vengono automaticamente equiparate a contaminazione o a fallimento del campione.",
             f"- Cutadapt 4.4: primer F `{forward}` e R `{reverse}`, ancorati al 5′, errore massimo 0.1, indel consentiti; rimozione facoltativa del primer opposto al 3′ con overlap minimo 12. Sono richiesti entrambi i primer della coppia; lunghezza residua minima 20. Coppie senza primer conservate separatamente.",
             "- Il primer R del PDF di consegna differisce dall'email. L'audit di 5.000 letture per file supporta la sequenza del PDF in tutte le piattaforme; questa decisione è esplicita in `metadata/experiment.json`. La concordanza dei dati supporta il preprocessing, ma non sostituisce la conferma del protocollo di laboratorio.",
             "- Gli indici Nextera da 10 basi sono registrati come metadati di demultiplexing; non vengono sottratti da R1/R2. Nessun trimming basato sulla qualità è stato applicato prima della selezione dei parametri.",
             f"- Audit residui: {residual_hits} primer esatti al prefisso su {residual_reads:,} letture controllate dopo trimming (prime 5.000 per file, tutte per i controlli); non è una verifica esaustiva di ogni residuo possibile.",
             "- Massimo due processi di analisi concorrenti, due thread per strumento; log dei comandi e versioni in `preprocess_v1/logs` e `provenance.json`.", "",
             "## Preparazione del confronto", "",
             f"La reference ufficiale Zymo v3 è stata scaricata e verificata durante la lettura dei record 16S: {len(reference_rows)} copie geniche, {refmeta['distinct_amplicons']} ampliconi distinguibili e lunghezze senza primer {lengths} bp. Le sequenze sono in `references/provisional_v3_amplicons.tsv`; non sono ancora una truth validata per queste librerie, perché manca il lotto. I circa 430 bp dell'email non vanno usati come lunghezza esatta senza specificarne le coordinate.", "",
             "FIGARO installato richiede letture di lunghezza uniforme. I file dopo trimming hanno lunghezze variabili: il benchmark dovrà rendere esplicito un input comune compatibile, riportare le esclusioni e mantenere un'analisi sul dataset completo per misurare il costo della normalizzazione. Non è corretto attribuire una mancata esecuzione su input incompatibili a inferiorità biologica di FIGARO. L'installazione locale è priva di metadati Git e contiene un'opzione FIGARO_CORES: versione e modifiche vanno verificate prima del benchmark pubblicabile.", "",
             "Successivamente: una raccomandazione per metodo/piattaforma, DADA2 con impostazioni condivise, rese per stadio e per replica, recupero degli ampliconi attesi e distanze di composizione, controlli separati. Il confronto storico/nuovo Almaviva resta interno. Questi risultati di QC non dimostrano ancora che Almaviva superi FIGARO.", ""]
    (root / "report_qc_preprocessing.md").write_text("\n".join(text))
    print(json.dumps({"summary": summary, "reference": refmeta}, indent=2))


if __name__ == "__main__":
    main()
