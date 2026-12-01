#!/usr/bin/env python3
"""Matched-filter and taxon/spatial diagnostics on uniform full-file samples.

Uses truth only for diagnostic taxon assignment, never to repair N or optimize
the recommender. Sampling is independent of quality, N status and taxonomy.
"""
import collections
import csv
import gzip
import hashlib
import json
import random
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]/'analyses/three_platform_mock'
RUN=ROOT/'comparison_v1'
OUT=ROOT/'yield_explanation_v1'
RC=str.maketrans('ACGT','TGCA')


def read(p):
    with p.open() as h:return list(csv.DictReader(h,delimiter='\t'))


def write(p,rows):
    with p.open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)


def record(h):
    head=h.readline()
    if not head:return None
    seq=h.readline().strip().upper();plus=h.readline();qual=h.readline().strip()
    assert head.startswith(b'@') and plus.startswith(b'+') and len(seq)==len(qual)
    return head,seq,qual


def main():
    OUT.mkdir(exist_ok=False);(OUT/'samples').mkdir()
    norm=json.loads((RUN/'normalization.json').read_text())
    params=json.loads((RUN/'selected_parameters.json').read_text())
    cases=[dict(label=p['technology']+'_'+p['method'],**p) for p in params]
    cases += [dict(label=f'common_224_224_EE{ee}',truncF=224,truncR=224,eeF=ee,eeR=ee) for ee in (1,2,4,8)]
    refs={}
    for r in read(RUN/'summary/provisional_expected_features.tsv'):refs[r['sequence']]=r['taxonomy']
    sequences=list(refs);species=sorted(set(refs.values()))
    # Classification uses only the first 120 known-coordinate bases per mate;
    # NextSeq N hotspots (163 F and 139 R after nominal primer removal) are outside.
    reference_arrays=np.array([list((s[:120]+s.translate(RC)[::-1][:120]).encode()) for s in sequences],dtype=np.uint8)
    ref_species=np.array([species.index(refs[s]) for s in sequences])
    results=[];taxa=[];spatial=[];taxon_cycles=[];classification=[];sampling=[]
    for item in norm:
        tech,sample=item['technology'],item['sample']
        if sample=='NegCtrl':continue
        n=item['output_pairs'];indices=set(random.Random(42).sample(range(n),10000));pairs=[]
        folder=RUN/'common_inputs'/tech
        with gzip.open(folder/f'{sample}_R1.fastq.gz','rb') as f,gzip.open(folder/f'{sample}_R2.fastq.gz','rb') as r:
            count=0
            while True:
                a,b=record(f),record(r)
                if a is None or b is None:
                    assert a is None and b is None;break
                assert a[0].split()[0].removesuffix(b'/1')==b[0].split()[0].removesuffix(b'/2')
                if count in indices:pairs.append((a,b))
                count+=1
        assert count==n and len(pairs)==10000
        dest=OUT/'samples'/tech;dest.mkdir(exist_ok=True)
        for d in (0,1):
            with gzip.open(dest/f'{sample}_R{d+1}.fastq.gz','wb',compresslevel=1) as h:
                for pair in pairs:h.write(pair[d][0]+pair[d][1]+b'\n+\n'+pair[d][2]+b'\n')
        sq=[np.array([list(p[d][1]) for p in pairs],dtype=np.uint8) for d in (0,1)]
        q=[np.array([list(p[d][2]) for p in pairs],dtype=np.int16)-33 for d in (0,1)]
        cumN=[np.cumsum(x==78,axis=1) for x in sq];cumlow=[np.cumsum(x<=2,axis=1) for x in q]
        cumEE=[np.cumsum(np.power(10.,-x/10.),axis=1) for x in q]
        assignment=np.full(10000,-1,dtype=int);best_ref=np.zeros(10000,dtype=int)
        for start in range(0,10000,500):
            observed=np.concatenate([s[start:start+500,:120] for s in sq],axis=1)
            known=np.isin(observed,[65,67,71,84]);support=known.sum(axis=1)
            dist=((observed[:,None,:]!=reference_arrays[None,:,:]) & known[:,None,:]).sum(axis=2)
            scores=np.stack([dist[:,ref_species==j].min(axis=1) for j in range(len(species))],axis=1)
            order=np.argsort(scores,axis=1);best=np.take_along_axis(scores,order[:,:1],axis=1)[:,0]
            second=np.take_along_axis(scores,order[:,1:2],axis=1)[:,0]
            good=(support>=200)&(best<=.03*support)&(second-best>=4)
            assignment[start:start+len(observed)]=np.where(good,order[:,0],-1)
            best_ref[start:start+len(observed)]=dist.argmin(axis=1)
        chosen=next(p for p in params if p['technology']==tech and p['method']=='almaviva')
        pn=(cumN[0][:,chosen['truncF']-1]>0)|(cumN[1][:,chosen['truncR']-1]>0)
        for state,selection in [('all',np.ones(10000,dtype=bool)),('N_in_selected',pn),('N_free_selected',~pn)]:
            classification.append(dict(technology=tech,sample=sample,stratum=state,pairs=int(selection.sum()),
                                      assigned=int(((assignment>=0)&selection).sum())))
        for case in cases:
            fi,ri=case['truncF']-1,case['truncR']-1
            nfail=(cumN[0][:,fi]>0)|(cumN[1][:,ri]>0)
            qfail=(cumlow[0][:,fi]>0)|(cumlow[1][:,ri]>0)
            efail=(cumEE[0][:,fi]>case['eeF'])|(cumEE[1][:,ri]>case['eeR'])
            passed=~(nfail|qfail|efail)
            results.append(dict(technology=tech,sample=sample,case=case['label'],pairs=10000,
                N_fail=int(nfail.sum()),lowQ_no_N_fail=int((qfail&~nfail).sum()),
                EE_only_fail=int((efail&~qfail&~nfail).sum()),passed=int(passed.sum()),
                pass_fraction=float(passed.mean()),pass_given_Nfree=float(passed.sum()/(~nfail).sum()),
                **{k:case[k] for k in ('truncF','truncR','eeF','eeR')}))
        native=next(r for r in results[::-1] if r['case']==tech+'_almaviva' and r['sample']==sample)
        for j,taxon in enumerate(species+['unassigned']):
            select=assignment==(j if taxon!='unassigned' else -1)
            taxa.append(dict(technology=tech,sample=sample,taxon=taxon,pairs=int(select.sum()),
                N_selected=int((select&pn).sum()),N_fraction=float(pn[select].mean()) if select.any() else None))
            for d,hot in ((0,163),(1,139)):
                taxon_cycles.append(dict(technology=tech,sample=sample,taxon=taxon,direction=d+1,
                    common_cycle=hot,pairs=int(select.sum()),N_at_cycle=int((select&(sq[d][:,hot-1]==78)).sum())))
        tiles=collections.defaultdict(list)
        for i,pair in enumerate(pairs):
            parts=pair[0][0].split()[0].decode().split(':');tile=':'.join(parts[3:5]);tiles[tile].append(i)
        for tile,ix in tiles.items():
            spatial.append(dict(technology=tech,sample=sample,lane_tile=tile,pairs=len(ix),N_selected=int(pn[ix].sum()),N_fraction=float(pn[ix].mean())))
        sampling.append(dict(technology=tech,sample=sample,source_pairs=n,selected_pairs=10000))
        print(tech,sample,'classified',int((assignment>=0).sum()),'N',int(pn.sum()),flush=True)
    write(OUT/'matched_filters.tsv',results);write(OUT/'N_by_taxon.tsv',taxa)
    write(OUT/'N_by_lane_tile.tsv',spatial);write(OUT/'taxon_hotspot_counts.tsv',taxon_cycles)
    write(OUT/'classification_coverage.tsv',classification);write(OUT/'sampling.tsv',sampling)
    (OUT/'provenance.json').write_text(json.dumps(dict(status='complete',sampling='10000 paired indices per complete common-input mock, uniform without replacement, seed42; input order preserved; samples saved',
        diagnostic_taxonomy='Nearest among 12 provisional reference amplicons using first120 bases each mate; N ignored; >=200 known bases; mismatch<=3%; >=4 mismatch margin to next species. Not independent taxonomic validation or ASV truth.',
        filter_contract='Phred33, truncQ2, maxN0, minLen20, fixed lengths; no quality modification or denoising',
        cases=cases,source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [RUN/'normalization.json',RUN/'selected_parameters.json',RUN/'summary/provisional_expected_features.tsv']},
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2)+'\n')


if __name__=='__main__':main()
