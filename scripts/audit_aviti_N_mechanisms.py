#!/usr/bin/env python3
"""Describe sampled pair losses by observed N morphology, without imputing bases."""
import collections
import csv
import gzip
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "analyses/three_platform_mock"
OUT = ROOT / "aviti_encoding_diagnosis_v1"


def rows(path):
    with path.open() as h:
        return list(csv.DictReader(h, delimiter="\t"))


def records(path):
    with gzip.open(path, "rb") as h:
        while header := h.readline():
            seq, plus, qual = (h.readline() for _ in range(3))
            assert header.startswith(b"@") and plus.startswith(b"+")
            yield header, seq.rstrip(b"\r\n"), plus, qual.rstrip(b"\r\n")


def write(name, data):
    with (OUT / name).open("w") as h:
        w = csv.DictWriter(h, fieldnames=list(data[0]), delimiter="\t")
        w.writeheader(); w.writerows(data)


def main():
    offsets = {(r["sample"],int(r["direction"]),r["read_id"]):int(r["raw_offset_0based"])
               for r in rows(OUT / "raw_to_common_lineage.tsv")}
    exact = {(int(r["direction"]),int(r["tile"]),int(r["cycle"]))
             for r in rows(ROOT / "yield_explanation_v1/fully_masked_tile_cycles.tsv") if r["technology"]=="AVITI"}
    near = {(1,21503,66),(2,20603,73),(2,20603,197)}
    result = []
    for s in [f"Mock{i}" for i in range(1,6)]:
        counts = {m:collections.Counter() for m in ("almaviva","figaro")}
        for first, second in zip(records(OUT/"raw_subset"/f"{s}_R1.fastq.gz"),
                                 records(OUT/"raw_subset"/f"{s}_R2.fastq.gz"),strict=True):
            ident = first[0].split()[0].decode()
            assert ident == second[0].split()[0].decode()
            tile = int(ident.split(":")[4])
            for method, lengths in [("almaviva",(219,229)),("figaro",(172,276))]:
                c=counts[method];c["pairs"]+=1
                alln=[]
                for direction,rec,length in zip((1,2),(first,second),lengths):
                    start=offsets[s,direction,ident];end=start+length
                    for match in re.finditer(b"N+",rec[1]):
                        for i in range(max(start,match.start()),min(end,match.end())):
                            alln.append(dict(terminal=match.end()==len(rec[1]),
                                isolated=match.end()-match.start()==1 and match.end()<len(rec[1]),
                                exact=(direction,tile,i+1) in exact,near=(direction,tile,i+1) in near))
                if not alln:continue
                c["pairs_with_N"]+=1
                c["pairs_with_terminal_N"]+=any(n["terminal"] for n in alln)
                c["pairs_with_internal_N"]+=any(not n["terminal"] for n in alln)
                c["pairs_with_isolated_internal_N"]+=any(n["isolated"] for n in alln)
                # Mutually exclusive attribution, descriptive rather than causal.
                if any(n["exact"] for n in alln):c["attributed_fully_N_hotspot"]+=1
                elif any(n["near"] for n in alln):c["attributed_nearly_N_hotspot"]+=1
                else:c["attributed_other_N"]+=1
                c["only_terminal_N"]+=all(n["terminal"] for n in alln)
                c["only_internal_N"]+=all(not n["terminal"] for n in alln)
                c["both_internal_and_terminal_N"]+=any(n["terminal"] for n in alln) and any(not n["terminal"] for n in alln)
        for method,c in counts.items():
            assert c["pairs_with_N"] == sum(c[k] for k in ("attributed_fully_N_hotspot","attributed_nearly_N_hotspot","attributed_other_N"))
            result.append(dict(sample=s,method=method,**c))
    write("pair_N_morphology.tsv",result)
    # Small NextSeq cross-check: copy original records; not a new full NextSeq audit.
    targets={1:{(2201,180),(2202,180)},2:{(2302,160)}}
    nex=[]
    for r in rows(ROOT/"metadata/raw_manifest.tsv"):
        if r["technology"]!="NextSeq" or r["sample"]!="Mock1":continue
        d=int(r["direction"]);wanted=targets[d].copy()
        for number,rec in enumerate(records(Path(r["path"])),1):
            tile=int(rec[0].split()[0].split(b":")[4])
            for t,cycle in sorted(wanted):
                if t!=tile:continue
                label=f"NextSeq_Mock1_R{d}_tile{tile}_cycle{cycle}.fastq"
                (OUT/"examples"/label).write_bytes(rec[0]+rec[1]+b"\n"+rec[2]+rec[3]+b"\n")
                i=cycle-1
                assert rec[1][i:i+1]==b"N" and rec[3][i:i+1]==b"#"
                nex.append(dict(sample="Mock1",direction=d,tile=tile,cycle=cycle,
                    read_id=rec[0].split()[0].decode(),record_number=number,
                    sequence_character="N",quality_character="#",quality_ascii=rec[3][i],
                    phred33=rec[3][i]-33,raw_path=r["path"],record_file=f"examples/{label}"))
                wanted.remove((t,cycle))
            if not wanted:break
        assert not wanted
    write("nextseq_character_crosscheck.tsv",nex)
    print(json.dumps(dict(status="passed",sampled_mock_pairs=50000,NextSeq_records_checked=len(nex))))


if __name__ == "__main__":
    main()
