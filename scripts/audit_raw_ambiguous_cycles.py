#!/usr/bin/env python3
"""Count N and low-Q positions in every delivered raw FASTQ, serially."""
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]/'analyses/three_platform_mock'
OUT=ROOT/'raw_ambiguity_audit_v1'


def write(path,rows):
    with path.open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)


def positions(text,character):
    start=0
    while True:
        i=text.find(character,start)
        if i<0:return
        yield i
        start=i+1


def main():
    OUT.mkdir(exist_ok=False)
    summary=[];cycles=[];distributions=[];quality=[]
    with (ROOT/'metadata/raw_manifest.tsv').open() as h:manifest=list(csv.DictReader(h,delimiter='\t'))
    for row in manifest:
        nc=collections.Counter();qc=collections.Counter();nq=collections.Counter();dist=collections.Counter()
        nreads=0;nbases=0;lowreads=0;both=0;maxlen=0;lengths=collections.Counter()
        with gzip.open(row['path'],'rb') as h:
            while head:=h.readline():
                seq=h.readline().strip().upper();plus=h.readline();q=h.readline().strip()
                assert head.startswith(b'@') and plus.startswith(b'+') and len(seq)==len(q)
                np=list(positions(seq,b'N'))
                qp=sorted(i for symbol in (b'!',b'"',b'#') for i in positions(q,symbol))
                nreads+=1;nbases+=len(seq);maxlen=max(maxlen,len(seq));lengths[len(seq)]+=1
                dist[len(np)]+=1;lowreads+=bool(qp);both+=bool(np and qp)
                nc.update(i+1 for i in np);qc.update(i+1 for i in qp);nq.update(q[i]-33 for i in np)
        common={k:row[k] for k in ('technology','sample','role','direction')}
        summary.append(dict(**common,reads=nreads,bases=nbases,reads_with_N=nreads-dist[0],
            fraction_reads_with_N=(nreads-dist[0])/nreads if nreads else 0,
            N_bases=sum(nc.values()),reads_with_Q_le_2=lowreads,reads_with_both=both,
            most_N_cycle=nc.most_common(1)[0][0] if nc else None,
            most_N_cycle_count=nc.most_common(1)[0][1] if nc else 0))
        for cycle in range(1,maxlen+1):
            bases=sum(n for length,n in lengths.items() if length>=cycle)
            cycles.append(dict(**common,cycle=cycle,reads_covering_cycle=bases,
                N_count=nc[cycle],Q_le_2_count=qc[cycle],N_fraction=nc[cycle]/bases if bases else 0))
        for n,count in sorted(dist.items()):distributions.append(dict(**common,N_per_read=n,reads=count))
        for q,count in sorted(nq.items()):quality.append(dict(**common,q=q,N_bases=count))
        print(row['technology'],row['sample'],row['direction'],nreads,'N%',round(100*(nreads-dist[0])/nreads,3),flush=True)
    write(OUT/'per_file_summary.tsv',summary);write(OUT/'by_cycle.tsv',cycles)
    write(OUT/'N_per_read.tsv',distributions);write(OUT/'quality_of_N.tsv',quality)
    (OUT/'provenance.json').write_text(json.dumps(dict(status='complete',scope='All delivered raw reads, no filtering, no random sample',
        interpretation='Presence and cycles of N/Q<=2 cannot establish whether basecaller or later delivery processing introduced masking',
        manifest_sha256=hashlib.sha256((ROOT/'metadata/raw_manifest.tsv').read_bytes()).hexdigest(),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2)+'\n')


if __name__=='__main__':main()
