#!/usr/bin/env python3
"""Study diagnostic: observed mate disagreement, not directional error truth.

Uses prefix samples and assay lengths 427/428, without expected ASV sequences.
No recommendations, original FASTQs or completed benchmark results are modified.
"""
import collections
import csv
import hashlib
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from almaviva.retention import _records, ReadFilterProfile

ROOT=Path(__file__).resolve().parents[2]/'analyses/three_platform_mock'
RUN=ROOT/'comparison_v1'
OUT=ROOT/'method_diagnostics_v1'
COMP=str.maketrans('ACGTN','TGCAN')


def align(forward,reverse,lengths=(427,428)):
    f=np.frombuffer(forward.upper().encode(),dtype=np.uint8)
    rc=np.frombuffer(reverse.upper().translate(COMP)[::-1].encode(),dtype=np.uint8)
    trials=[]
    for length in lengths:
        start=max(0,length-len(rc));end=min(len(f),length)
        if end-start<60:continue
        a=f[start:end];b=rc[start-(length-len(rc)):end-(length-len(rc))]
        valid=np.isin(a,[65,67,71,84]) & np.isin(b,[65,67,71,84])
        if valid.sum()<60:continue
        mismatch=(a!=b)&valid
        trials.append((float(mismatch.sum()/valid.sum()),length,start,end,valid,mismatch))
    trials.sort(key=lambda t:(t[0],t[1]))
    if len(trials)<2 or trials[0][0]>.1 or trials[1][0]-trials[0][0]<.05:return None
    return trials[0]


def main():
    OUT.mkdir(exist_ok=False)
    params=json.loads((RUN/'selected_parameters.json').read_text())
    aggregates={};samples=[]
    for tech in ('AVITI','MiSeq','NextSeq'):
        candidates=[p for p in params if p['technology']==tech]
        for sample in [f'Mock{i}' for i in range(1,6)]:
            directory=RUN/'common_inputs'/tech
            seen=accepted=0;passing=collections.Counter()
            for f,r in itertools.islice(zip(_records(directory/f'{sample}_R1.fastq.gz'),
                                          _records(directory/f'{sample}_R2.fastq.gz'),strict=True),5000):
                if f[0]!=r[0]:raise ValueError('Unmatched read IDs')
                seen+=1
                alignment=align(f[1],r[1])
                if alignment is None:continue
                accepted+=1
                rate,length,start,end,valid,mismatches=alignment
                fq=np.frombuffer(f[2].encode(),dtype=np.uint8).astype(float)-33
                rq=np.frombuffer(r[2].encode(),dtype=np.uint8).astype(float)-33
                pf=10**(-fq[start:end]/10)
                pr=10**(-rq[length-end:length-start][::-1]/10)
                # Formula assumes independent, symmetric substitution errors.
                predicted=pf+pr-(4/3)*pf*pr
                fprofile=ReadFilterProfile.build(f[1],f[2],33)
                rprofile=ReadFilterProfile.build(r[1],r[2],33)
                strata=['all_confident_pairs']
                for p in candidates:
                    if fprofile.passes(p['truncF'],p['eeF']) and rprofile.passes(p['truncR'],p['eeR']):
                        strata.append(p['method']);passing[p['method']]+=1
                for stratum in strata:
                    key=tech,stratum,length
                    group=aggregates.setdefault(key,np.zeros((3,length)))
                    group[0,start:end]+=valid
                    group[1,start:end]+=mismatches
                    group[2,start:end]+=predicted*valid
            samples.append(dict(technology=tech,sample=sample,sampled_pairs=seen,confident_alignment_pairs=accepted,
                                almaviva_passing_confident_pairs=passing['almaviva'],figaro_passing_confident_pairs=passing['figaro']))
            print(tech,sample,seen,accepted,flush=True)
    rows=[]
    for (tech,stratum,length),values in aggregates.items():
        for pos in np.where(values[0]>0)[0]:
            n,m,e=values[:,pos]
            p=next((p for p in params if p['technology']==tech and p['method']==stratum),None)
            rows.append(dict(technology=tech,stratum=stratum,insert_length=length,locus_position_1based=int(pos+1),
                reverse_cycle_1based=int(length-pos),paired_observations=int(n),disagreements=int(m),
                observed_disagreement_fraction=m/n,nominal_predicted_disagreement_fraction=e/n,
                in_selected_overlap=(p['truncF']>=pos+1 and p['truncR']>=length-pos) if p else None))
    for name,table in [('overlap_cycles.tsv',rows),('sampling.tsv',samples)]:
        with (OUT/name).open('w') as handle:
            writer=csv.DictWriter(handle,fieldnames=list(table[0]),delimiter='\t');writer.writeheader();writer.writerows(table)
    (OUT/'provenance.json').write_text(json.dumps(dict(
        sample_policy='first 5000 pairs per mock; five mocks per platform; controls excluded',
        alignment='427/428 bp insert hypotheses; full-read overlap >=60 known bases; <=10% disagreement and >=5 percentage point margin to second hypothesis',
        filtering='all_confident_pairs and subsets passing each already-selected candidate; no retraining or parameter selection',
        interpretation='Mate disagreements cannot identify which direction is wrong, nor detect errors already present in both molecules; confidence filtering and prefix sampling introduce ascertainment limits. Nominal model assumes independent symmetric substitutions.',
        candidate_scope='Statistics use full available read overlap, including positions excluded by selected truncation; in_selected_overlap indicates which would be double-covered after trimming.',
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2)+'\n')


if __name__=='__main__':main()
