#!/usr/bin/env python3
"""Count pairs whose N cannot be removed by any admissible 3-prime truncation."""
import collections
import csv
import gzip
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]/'analyses/three_platform_mock'
RUN=ROOT/'comparison_v1'
OUT=ROOT/'raw_ambiguity_audit_v1'


def record(h):
    head=h.readline()
    if not head:return None
    seq=h.readline().strip();h.readline();h.readline()
    return head.split()[0].removesuffix(b'/1').removesuffix(b'/2'),seq


def n_free_geometry_possible(length_f,length_r,first_n_f,first_n_r,required_total=448):
    max_f=min(length_f,first_n_f-1)
    max_r=min(length_r,first_n_r-1)
    return min(max_f,max_r)>=20 and max_f+max_r>=required_total


def main():
    norm=json.loads((RUN/'normalization.json').read_text())
    params=json.loads((RUN/'selected_parameters.json').read_text())
    rows=[];positions=[]
    for item in norm:
        tech,sample=item['technology'],item['sample']
        if sample=='NegCtrl':continue
        minf=428+20-item['length_R'];minr=428+20-item['length_F']
        counts=collections.Counter();cycles=[collections.Counter(),collections.Counter()];n=0
        with gzip.open(RUN/'common_inputs'/tech/f'{sample}_R1.fastq.gz','rb') as f, gzip.open(RUN/'common_inputs'/tech/f'{sample}_R2.fastq.gz','rb') as r:
            while True:
                a,b=record(f),record(r)
                if a is None or b is None:
                    assert a is None and b is None;break
                assert a[0]==b[0]
                assert len(a[1])==item['length_F'] and len(b[1])==item['length_R']
                first=[]
                for d,rec in enumerate((a,b)):
                    seq=rec[1].upper();i=seq.find(b'N');first.append(i+1 if i>=0 else 1000000)
                    while i>=0:
                        cycles[d][i+1]+=1;i=seq.find(b'N',i+1)
                counts['any_N']+=min(first)<1000000
                counts['forced_prefix_N']+=(first[0]<=minf or first[1]<=minr)
                counts['unavoidable_N']+=not n_free_geometry_possible(item['length_F'],item['length_R'],*first)
                for p in [p for p in params if p['technology']==tech]:
                    counts[p['method']+'_N']+=(first[0]<=p['truncF'] or first[1]<=p['truncR'])
                n+=1
        assert n==item['output_pairs']
        rows.append(dict(technology=tech,sample=sample,pairs=n,minimum_F=minf,minimum_R=minr,
                         **{k:counts[k] for k in ('any_N','forced_prefix_N','unavoidable_N','almaviva_N','figaro_N')}))
        for d in (0,1):
            for cycle,count in sorted(cycles[d].items()):
                positions.append(dict(technology=tech,sample=sample,direction=d+1,cycle=cycle,N_count=count))
        print(tech,sample,'N unavoidable %',round(counts['unavoidable_N']/n*100,3),flush=True)
    for name,data in [('unavoidable_N.tsv',rows),('common_input_N_cycles.tsv',positions)]:
        with (OUT/name).open('w') as h:
            w=csv.DictWriter(h,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)


if __name__=='__main__':main()
