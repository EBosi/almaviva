#!/usr/bin/env python3
"""Independent byte-level AVITI audit; never imports the previous FASTQ counters.

Reads delivered files in full, extracts unchanged records, checks supplied MD5s,
and traces a previously selected uniform subset back to the delivered bytes.
"""
import collections
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STUDY = ROOT / "analyses/three_platform_mock"
OUT = STUDY / "aviti_encoding_diagnosis_v1"
HOT = {1: {20703: [245], 20903: [53], 21103: [299], 21203: [72]},
       2: {20803: [251, 294], 21503: [197], 21802: [29]}}


def records(path):
    with gzip.open(path, "rb") as handle:
        for number, header in enumerate(handle, 1):
            seq, plus, qual = (handle.readline() for _ in range(3))
            assert header.startswith(b"@") and plus.startswith(b"+")
            assert qual.endswith(b"\n") and len(seq.rstrip(b"\r\n")) == len(qual.rstrip(b"\r\n"))
            yield number, (header, seq, plus, qual)


def write_table(name, rows):
    with (OUT / name).open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    OUT.mkdir(exist_ok=False)
    (OUT / "raw_subset").mkdir()
    (OUT / "examples").mkdir()
    manifest = list(csv.DictReader((STUDY / "metadata/raw_manifest.tsv").open(), delimiter="\t"))
    supplied = {Path(line.split()[1]).name: line.split()[0]
                for line in (ROOT / "AVITI/md5sum.txt").read_text().splitlines() if line.strip()}
    checksums, summaries, examples, lineage, neighborhoods = [], [], [], [], []
    runs = collections.Counter()
    for row in manifest:
        if row["technology"] != "AVITI":
            continue
        sample, direction, path = row["sample"], int(row["direction"]), Path(row["path"])
        md5, sha = hashlib.md5(), hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
                md5.update(block); sha.update(block)
        assert md5.hexdigest() == supplied[path.name]
        checksums.append(dict(path=str(path), md5=md5.hexdigest(), sha256=sha.hexdigest(), delivery_md5_match=True))
        common = {}
        subset = STUDY / "yield_explanation_v1/samples/AVITI" / f"{sample}_R{direction}.fastq.gz"
        if not subset.exists():
            subset = STUDY / "comparison_v1/common_inputs/AVITI" / f"{sample}_R{direction}.fastq.gz"
        for _, rec in records(subset):
            ident = rec[0].split()[0]
            assert ident not in common
            common[ident] = (rec[1].rstrip(b"\r\n"), rec[3].rstrip(b"\r\n"))
        counts, q_for_n, flank = collections.Counter(), collections.Counter(), collections.defaultdict(collections.Counter)
        stored = set()
        with gzip.open(OUT / "raw_subset" / f"{sample}_R{direction}.fastq.gz", "wb", compresslevel=1) as target:
            for number, rec in records(path):
                ident = rec[0].split()[0]
                seq, qual = rec[1].rstrip(b"\r\n"), rec[3].rstrip(b"\r\n")
                tile = int(ident.split(b":")[4])
                counts["reads"] += 1
                counts["bases"] += len(seq)
                counts["sequence_N_bases"] += seq.count(b"N")
                counts["quality_N_characters"] += qual.count(b"N")
                counts["quality_exclamations"] += qual.count(b"!")
                if b"N" in seq:
                    counts["reads_with_sequence_N"] += 1
                    for match in re.finditer(b"N+", seq):
                        start, end = match.span()
                        kind = "terminal" if end == len(seq) else "internal"
                        runs[sample, direction, kind, end-start] += 1
                        counts[f"{kind}_N_bases"] += end-start
                        if kind == "internal" and end-start == 1:
                            counts["isolated_internal_N_bases"] += 1
                        q_for_n.update(qual[start:end])
                for cycle in HOT[direction].get(tile, []):
                    i = cycle - 1
                    c = flank[tile, cycle]
                    c["reads"] += 1
                    c["N"] += seq[i:i+1] == b"N"
                    if 0 < i < len(seq)-1:
                        c["both_neighbors_called"] += seq[i-1] in b"ACGT" and seq[i+1] in b"ACGT"
                        c["both_neighbors_Q30"] += min(qual[i-1], qual[i+1]) >= 63
                    if (tile, cycle) not in stored:
                        label = f"{sample}_R{direction}_tile{tile}_cycle{cycle}"
                        (OUT / "examples" / f"{label}.fastq").write_bytes(b"".join(rec))
                        for pos, reason in [(i, "hotspot_N"), (qual.find(b"N"), "quality_character_N")]:
                            if pos < 0:
                                continue
                            examples.append(dict(sample=sample, direction=direction, raw_path=str(path), record_number=number,
                                read_id=ident.decode(), tile=tile, cycle=pos+1, reason=reason,
                                sequence_character=chr(seq[pos]), quality_character=chr(qual[pos]),
                                quality_ascii=qual[pos], phred33=qual[pos]-33,
                                sequence_context=seq[max(0,pos-5):pos+6].decode(),
                                quality_context=qual[max(0,pos-5):pos+6].decode(), record_file=f"examples/{label}.fastq"))
                        stored.add((tile, cycle))
                if ident in common:
                    cseq, cqual = common.pop(ident)
                    offsets = [m.start() for m in re.finditer(b"(?=" + re.escape(cseq) + b")", seq)]
                    offsets = [offset for offset in offsets if qual[offset:offset+len(cqual)] == cqual]
                    assert len(offsets) == 1, (sample, direction, ident, offsets)
                    offset = offsets[0]
                    counts["traced_reads"] += 1
                    counts["traced_common_N_bases"] += cseq.count(b"N")
                    lineage.append(dict(sample=sample, direction=direction, read_id=ident.decode(), raw_offset_0based=offset,
                                        common_length=len(cseq), N_bases=cseq.count(b"N"), sequence_and_quality_identical=True))
                    target.write(b"".join(rec))
        assert not common, (sample, direction, len(common))
        assert counts["sequence_N_bases"] == sum(q_for_n.values())
        counts["N_with_quality_exclamation"] = q_for_n[33]
        summaries.append(dict(sample=sample, direction=direction, **counts,
                              quality_ascii_at_N=json.dumps(dict(sorted(q_for_n.items())))))
        for (tile, cycle), c in flank.items():
            neighborhoods.append(dict(sample=sample, direction=direction, tile=tile, cycle=cycle, **c))
        print(sample, direction, "reads", counts["reads"], "traced", counts["traced_reads"], flush=True)
    write_table("raw_summary.tsv", summaries)
    write_table("raw_checksums.tsv", checksums)
    write_table("raw_character_examples.tsv", examples)
    write_table("raw_to_common_lineage.tsv", lineage)
    write_table("hotspot_neighbors.tsv", neighborhoods)
    write_table("N_run_lengths.tsv", [dict(sample=s, direction=d, kind=k, length=n, runs=count)
                                      for (s,d,k,n),count in sorted(runs.items())])
    (OUT / "byte_validation.json").write_text(json.dumps(dict(status="passed", files=len(summaries),
        scope="All 12 delivered AVITI FASTQs, including negative control; plain gzip byte reader",
        traced_reads=sum(x["traced_reads"] for x in summaries),
        selected_subset="Previously frozen uniform 10000 pairs per mock, plus every common-input control pair",
        all_delivery_md5_match=True, all_traced_sequence_and_quality_slices_identical=True,
        interpretation="Lineage verifies only delivered FASTQ -> common input, not steps before delivery",
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()), indent=2)+"\n")


if __name__ == "__main__":
    main()
