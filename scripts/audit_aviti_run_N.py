#!/usr/bin/env python3
"""Read-only, full-depth paired AVITI audit of N, quality bytes and tile/cycle patterns.

Use the original 16S directory and campionirimossi, never reformatted copies.
The original archive supplies compressed-file CRC/size checks, not vendor MD5s.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import re
import zipfile
import zlib
from pathlib import Path

import numpy as np


class CheckedReader:
    def __init__(self, handle):
        self.handle = handle
        self.sha = hashlib.sha256()
        self.crc = 0
        self.bytes = 0

    def read(self, size=-1):
        data = self.handle.read(size)
        self.sha.update(data)
        self.crc = zlib.crc32(data, self.crc)
        self.bytes += len(data)
        return data


def read_record(handle):
    header = handle.readline()
    if not header:
        return None
    sequence, plus, quality = (handle.readline() for _ in range(3))
    assert header.startswith(b"@") and plus.startswith(b"+") and quality.endswith(b"\n")
    seq, qual = sequence.rstrip(b"\r\n"), quality.rstrip(b"\r\n")
    assert len(seq) == len(qual) and len(seq) > 0
    return header.rstrip(b"\r\n"), seq, qual


def table(path, rows):
    with path.open("w") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    inp, out = args.input.resolve(), args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    (out / "examples").mkdir()
    files = sorted(list((inp / "16S").glob("*.fastq.gz")) +
                   list((inp / "16S/campionirimossi").glob("*.fastq.gz")))
    with zipfile.ZipFile(inp / "16S.zip") as archive:
        archived = {Path(x.filename).name: (x.CRC,x.file_size) for x in archive.infolist() if not x.is_dir()}
    assert len(files)==len(archived) and {p.name for p in files}==set(archived)
    pairs = {}
    manifest = []
    for path in files:
        match = re.fullmatch(r"(.+)_R([12])_001.fastq.gz",path.name)
        assert match, path
        sample, d = match[1], int(match[2])
        assert d not in pairs.setdefault(sample,{})
        pairs[sample][d] = path
        manifest.append(dict(sample=sample,direction=d,path=str(path),bytes=path.stat().st_size,
                             existing_removed_folder="campionirimossi" in path.parts))
    assert all(set(x)=={1,2} for x in pairs.values())
    table(out / "input_manifest.tsv",manifest)
    pooled = {}; exemplars = {}; summaries = []; pair_rows = []; checksums = []; tile_rows = []; windows = []
    nrun = collections.Counter()
    with (out / "sample_tile_N_cycles.tsv").open("w") as detail:
        dw = csv.writer(detail,delimiter="\t")
        dw.writerow(["sample","run","lane","tile","direction","cycle","reads_covering","N_count","N_Q0_count","N_fraction"])
        for sample, paths in sorted(pairs.items()):
            raw = [paths[d].open("rb") for d in (1,2)]
            checked = [CheckedReader(h) for h in raw]
            gz = [gzip.GzipFile(fileobj=h,mode="rb") for h in checked]
            stats = [collections.Counter() for _ in (1,2)]
            ascii_n = [collections.Counter() for _ in (1,2)]
            bytile = {}; length_counts = [collections.Counter() for _ in (1,2)]
            windows_local = {}
            pc = collections.Counter(pairs=0,pairs_with_N=0,pairs_with_nonterminal_N=0,
                pairs_with_isolated_internal_N=0,pairs_only_3prime_N=0,pairs_N_both_mates=0)
            try:
                while True:
                    records = [read_record(h) for h in gz]
                    if records == [None,None]:break
                    assert all(r is not None for r in records), sample
                    assert records[0][0].split()[0] == records[1][0].split()[0], sample
                    pc["pairs"] += 1
                    flags = []
                    for d,(header,seq,qual) in enumerate(records,1):
                        c = stats[d-1]
                        length = len(seq)
                        length_counts[d-1][length] += 1
                        assert length == 300, (sample,d,length)  # This delivery is fixed-length PE300.
                        fields = header.split()[0].split(b":")
                        assert len(fields)==7
                        run=b":".join(fields[:3]).decode().lstrip("@")
                        lane,tile=fields[3].decode(),fields[4].decode()
                        key=(run,lane,tile,d)
                        if key not in bytile:
                            bytile[key]=dict(reads=0,reads_with_N=0,N=np.zeros(300,dtype=np.int64),
                                           Q0=np.zeros(300,dtype=np.int64))
                        t=bytile[key];t["reads"]+=1
                        c["reads"]+=1;c["bases"]+=length
                        c["quality_N_characters"]+=qual.count(b"N")
                        c["quality_exclamations"]+=qual.count(b"!")
                        # Record the exact byte ranges used by ShortRead's installed heuristic.
                        for chunk in (100000,1000000):
                            offset=(pc["pairs"]-1)%chunk
                            if offset<10000:
                                wk=(d,chunk,(pc["pairs"]-1)//chunk)
                                mn,mx,n=windows_local.get(wk,(127,0,0))
                                windows_local[wk]=(min(mn,min(qual)),max(mx,max(qual)),n+1)
                        anyn=nonterminal=isolated=False
                        if b"N" in seq:
                            anyn=True;c["reads_with_N"]+=1;t["reads_with_N"]+=1
                            for match in re.finditer(b"N+",seq):
                                start,end=match.span();size=end-start
                                kind="three_prime" if end==length else "nonterminal_3prime"
                                nrun[sample,d,kind,size]+=1
                                c[f"{kind}_N_bases"]+=size
                                c["N_bases"]+=size
                                if end<length:nonterminal=True
                                if size==1 and start>0 and end<length and seq[start-1] in b"ACGT" and seq[end] in b"ACGT":
                                    isolated=True;c["isolated_internal_N_bases"]+=1
                                ascii_n[d-1].update(qual[start:end])
                                for i in range(start,end):
                                    t["N"][i]+=1;t["Q0"][i]+=qual[i]==33
                                    if (*key,i+1) not in exemplars:
                                        exemplars[*key,i+1]=(sample,str(paths[d]),pc["pairs"],header,seq,qual)
                        flags.append((anyn,nonterminal,isolated))
                    pc["pairs_with_N"]+=any(x[0] for x in flags)
                    pc["pairs_with_nonterminal_N"]+=any(x[1] for x in flags)
                    pc["pairs_with_isolated_internal_N"]+=any(x[2] for x in flags)
                    pc["pairs_only_3prime_N"]+=any(x[0] for x in flags) and not any(x[1] for x in flags)
                    pc["pairs_N_both_mates"]+=all(x[0] for x in flags)
            finally:
                for h in gz:h.close()
                for h in raw:h.close()
            for d in (1,2):
                c=stats[d-1];h=checked[d-1]
                assert h.bytes==paths[d].stat().st_size
                assert (h.crc,h.bytes)==archived[paths[d].name], paths[d]
                checksums.append(dict(path=str(paths[d]),sha256=h.sha.hexdigest(),crc32=h.crc,
                                      zip_crc_and_size_match=True))
                fields=["reads","bases","reads_with_N","N_bases","quality_N_characters","quality_exclamations",
                        "three_prime_N_bases","nonterminal_3prime_N_bases","isolated_internal_N_bases"]
                summaries.append(dict(sample=sample,direction=d,**{k:c[k] for k in fields},
                    N_Q0_bases=ascii_n[d-1][33],N_quality_ascii=json.dumps(dict(ascii_n[d-1])),
                    read_lengths=json.dumps(dict(length_counts[d-1]))))
            pair_rows.append(dict(sample=sample,existing_removed_folder="campionirimossi" in paths[1].parts,**pc))
            for (d,chunk,index),(mn,mx,n) in windows_local.items():
                windows.append(dict(sample=sample,direction=d,chunk_size=chunk,chunk_index=index,
                    examined_reads=n,min_ascii=mn,max_ascii=mx,
                    heuristic_class="SFastqQuality" if mn>58 and mx>74 else "FastqQuality"))
            for key,t in bytile.items():
                run,lane,tile,d=key
                tile_rows.append(dict(sample=sample,run=run,lane=lane,tile=tile,direction=d,
                                      reads=t["reads"],reads_with_N=t["reads_with_N"],N_bases=int(t["N"].sum())))
                if key not in pooled:
                    pooled[key]=dict(reads=0,samples=0,N=np.zeros(300,dtype=np.int64),Q0=np.zeros(300,dtype=np.int64),
                        N_samples=np.zeros(300,dtype=np.int64),all_N_samples=np.zeros(300,dtype=np.int64))
                p=pooled[key];p["reads"]+=t["reads"];p["samples"]+=1
                p["N"]+=t["N"];p["Q0"]+=t["Q0"]
                p["N_samples"]+=t["N"]>0;p["all_N_samples"]+=t["N"]==t["reads"]
                for i in np.flatnonzero(t["N"]):
                    dw.writerow([sample,run,lane,tile,d,i+1,t["reads"],t["N"][i],t["Q0"][i],t["N"][i]/t["reads"]])
            detail.flush()
            table(out/"per_file.tsv",summaries);table(out/"per_sample_pairs.tsv",pair_rows)
            print(sample,"pairs",pc["pairs"],"N_pairs_pct",round(100*pc["pairs_with_N"]/pc["pairs"],3),flush=True)
    cycle_rows=[]
    for (run,lane,tile,d),p in pooled.items():
        for i in range(300):
            cycle_rows.append(dict(run=run,lane=lane,tile=tile,direction=d,cycle=i+1,
                reads_covering=p["reads"],samples_covering=p["samples"],N_count=int(p["N"][i]),
                N_Q0_count=int(p["Q0"][i]),samples_with_N=int(p["N_samples"][i]),
                samples_all_N=int(p["all_N_samples"][i]),N_fraction=p["N"][i]/p["reads"]))
    table(out/"pooled_tile_cycles.tsv",cycle_rows)
    table(out/"sample_tiles.tsv",tile_rows);table(out/"input_checksums.tsv",checksums)
    table(out/"autodetection_windows.tsv",windows)
    table(out/"N_run_lengths.tsv",[dict(sample=s,direction=d,kind=k,length=n,runs=v)
          for (s,d,k,n),v in sorted(nrun.items())])
    top=sorted(cycle_rows,key=lambda x:(x["N_fraction"],x["N_count"]),reverse=True)[:30]
    table(out/"top_tile_cycles.tsv",top)
    example_rows=[]
    for row in top:
        run,lane,tile,d,cycle=(row[k] for k in ("run","lane","tile","direction","cycle"))
        s,path,number,header,seq,qual=exemplars[run,lane,tile,d,cycle]
        name=f"R{d}_lane{lane}_tile{tile}_cycle{cycle}.fastq"
        (out/"examples"/name).write_bytes(header+b"\n"+seq+b"\n+\n"+qual+b"\n")
        i=cycle-1
        example_rows.append(dict(sample=s,path=path,record_number=number,read_id=header.decode(),direction=d,
            tile=tile,cycle=cycle,sequence_character=chr(seq[i]),quality_character=chr(qual[i]),
            quality_ascii=qual[i],phred33=qual[i]-33,sequence_context=seq[max(0,i-5):i+6].decode(),
            quality_context=qual[max(0,i-5):i+6].decode(),example=f"examples/{name}"))
    table(out/"character_examples.tsv",example_rows)
    (out/"provenance.json").write_text(json.dumps(dict(status="complete",input=str(inp),
        samples=len(pairs),files=len(files),reads_scanned=sum(r["reads"] for r in summaries),
        full_depth=True,zip_crc_and_size_all_match=True,
        fixed_read_length=300,one_based_cycles="Positions within delivered FASTQ mates; not absolute run cycles",
        tile_geometry="Use header identifiers; no assumption of physical layout",
        morphology="3prime means N run reaches last base; isolated_internal requires both adjacent bases A/C/G/T",
        resource_use="One process; sequential samples; no ASV inference",
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2)+"\n")


if __name__=="__main__":main()
