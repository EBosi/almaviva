#!/usr/bin/env python3
"""Full raw-file audit of N masking by sample, mate, lane, tile and cycle."""
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]/'analyses/three_platform_mock'
OUT=ROOT/'yield_explanation_v1'


def main():
    with (ROOT/'metadata/raw_manifest.tsv').open() as h:manifest=list(csv.DictReader(h,delimiter='\t'))
    summary=[];cycles=[]
    for row in manifest:
        if row['role']!='sample':continue
        counts=collections.defaultdict(collections.Counter)
        ncycles=collections.defaultdict(collections.Counter)
        with gzip.open(row['path'],'rb') as h:
            while head:=h.readline():
                seq=h.readline().strip().upper();h.readline();q=h.readline().strip()
                assert len(seq)==len(q)
                parts=head.split()[0].split(b':');assert len(parts)==7
                key=(parts[3].decode(),parts[4].decode())
                counts[key]['reads']+=1
                i=seq.find(b'N')
                counts[key]['reads_with_N']+=i>=0
                while i>=0:
                    ncycles[key][i+1]+=1;counts[key]['N_bases']+=1
                    counts[key]['N_Q_le_2']+=q[i]-33<=2
                    i=seq.find(b'N',i+1)
        for (lane,tile),count in counts.items():
            common=dict(technology=row['technology'],sample=row['sample'],direction=row['direction'],lane=lane,tile=tile)
            summary.append(dict(**common,reads=count['reads'],reads_with_N=count['reads_with_N'],
                N_bases=count['N_bases'],N_Q_le_2=count['N_Q_le_2']))
            for cycle,n in sorted(ncycles[lane,tile].items()):
                cycles.append(dict(**common,cycle=cycle,N_count=n,tile_reads=count['reads'],
                                   N_fraction=n/count['reads']))
        print(row['technology'],row['sample'],row['direction'],'tiles',len(counts),flush=True)
    for name,rows in [('tile_raw_summary.tsv',summary),('tile_raw_N_cycles.tsv',cycles)]:
        with (OUT/name).open('w') as h:
            w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    (OUT/'tile_audit_provenance.json').write_text(json.dumps(dict(status='complete',scope='All original raw reads in 30 mock FASTQs; no sampling; controls excluded',
        header_parsing='Seven colon-separated fields; lane=field4, tile=field5, as encoded in delivered headers; no inference of physical tile geometry across vendors',
        interpretation='A whole-tile N at a fixed cycle is consistent with tile/cycle masking or failure; does not identify which upstream step caused it',
        manifest_sha256=hashlib.sha256((ROOT/'metadata/raw_manifest.tsv').read_bytes()).hexdigest(),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2)+'\n')


if __name__=='__main__':main()
