#!/usr/bin/env python3
"""Score a controlled NextSeq error-estimator intervention against frozen truth."""
import argparse
import collections
import csv
import hashlib
import itertools
import json
from pathlib import Path

from almaviva.truth import ExpectedFeature, ObservedFeature, canonical_sequence, evaluate_truth

ROOT=Path(__file__).resolve().parents[2]/'analyses/three_platform_mock'
BASE=ROOT/'comparison_v1'
RUN=ROOT/'nextseq_binned_error_v1'
OUT=RUN/'summary'


def read(p):
    with p.open() as h:return list(csv.DictReader(h,delimiter='\t'))


def write(p,rows):
    with p.open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)


def main():
    global RUN, OUT
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,default=RUN)
    args=parser.parse_args()
    RUN=args.run.resolve();OUT=RUN/'summary'
    assert json.loads((RUN/'provenance.json').read_text())['status']=='complete'
    OUT.mkdir(exist_ok=False)
    expected=[ExpectedFeature(r['feature_id'],r['sequence'],float(r['expected_abundance']),r['taxonomy'])
              for r in read(BASE/'summary/provisional_expected_features.tsv')]
    truth={canonical_sequence(e.sequence) for e in expected}
    mask={r['sequence'] for r in read(BASE/'negative_control_sensitivity_v1/removal_masks.tsv')
          if r['technology']=='NextSeq' and r['policy']=='enrichment_100x'}
    previous={(r['method'],r['sample']):r for r in read(BASE/'summary/per_sample_metrics.tsv') if r['technology']=='NextSeq'}
    sources=[BASE/'summary/provisional_expected_features.tsv',BASE/'negative_control_sensitivity_v1/removal_masks.tsv']
    rows=[];allobs={};stability=[]
    for method,model in itertools.product(('almaviva','figaro'),('standard','binned')):
        folder=BASE/'dada2/NextSeq'/method if model=='standard' else RUN/method
        assert (folder/'COMPLETE').exists()
        obs=collections.defaultdict(collections.Counter)
        path=folder/'asvs_by_sample.tsv';sources.append(path)
        for r in read(path):obs[r['sample']][canonical_sequence(r['sequence'])]+=int(r['abundance'])
        for track in read(folder/'tracking.tsv'):
            sample=track['sample'];counts=obs[sample];allobs[method,model,sample]=counts
            total=sum(counts.values());assert total==int(track['nonchim_pairs'])
            baseline=previous[method,sample]
            assert int(track['input_pairs'])==int(baseline['input_pairs'])
            assert int(track['filtered_pairs'])==int(baseline['filtered_pairs'])
            for blank,fraction in itertools.product((False,True),(0.,.001)):
                kept={s:n for s,n in counts.items() if (not blank or s not in mask) and n>=fraction*total}
                metrics,_=evaluate_truth(expected,[ObservedFeature(s,n) for s,n in kept.items()])
                result=dict(method=method,error_model=model,sample=sample,role=track['role'],
                    blank_mask='frozen_100x' if blank else 'none',minimum_fraction=fraction,
                    input_pairs=int(track['input_pairs']),filtered_pairs=int(track['filtered_pairs']),
                    merged_pairs=int(track['merged_pairs']),nonchim_pairs=total,postfilter_pairs=sum(kept.values()),
                    retained_fraction=sum(kept.values())/int(track['input_pairs']),**metrics)
                rows.append(result)
                if model=='standard' and not blank and fraction==0:
                    for k in ('tp','fp','fn','f1','bray_curtis'):
                        assert abs(float(metrics[k])-float(baseline[k]))<1e-12
    for method,sample in itertools.product(('almaviva','figaro'),[f'Mock{i}' for i in range(1,6)]+['NegCtrl']):
        original=allobs[method,'standard',sample];updated=allobs[method,'binned',sample]
        for seq in sorted(set(original)|set(updated)):
            stability.append(dict(method=method,sample=sample,sequence=seq,
                sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),expected=seq in truth,
                standard_count=original[seq],binned_count=updated[seq],
                presence='both' if original[seq] and updated[seq] else 'standard_only' if original[seq] else 'binned_only'))
    write(OUT/'per_sample_metrics.tsv',rows);write(OUT/'asv_stability.tsv',stability)
    means=[]
    for method,model,blank,fraction in itertools.product(('almaviva','figaro'),('standard','binned'),('none','frozen_100x'),(0.,.001)):
        subset=[r for r in rows if r['role']=='sample' and (r['method'],r['error_model'],r['blank_mask'],r['minimum_fraction'])==(method,model,blank,fraction)]
        assert len(subset)==5
        means.append(dict(method=method,error_model=model,blank_mask=blank,minimum_fraction=fraction,
            **{f'mean_{k}':sum(float(r[k]) for r in subset)/5 for k in
               ('precision','recall','f1','bray_curtis','retained_fraction','fp','fn','nonchim_pairs')}))
    write(OUT/'mean_metrics.tsv',means)
    (OUT/'provenance.json').write_text(json.dumps(dict(status='complete',
        scoring='Exact canonical matching; same 12-amplicon provisional genomic truth and composition weights',
        abundance_filter='Inclusive 0.1% of each original nonchimeric table for its model, before blank or abundance removal',
        blank_mask='Frozen NextSeq 100x mask from prior analysis, not reselected for a better score',
        experimental_unit='Five mock samples; two methods and alternative error models are not independent replicates',
        caution='Development sensitivity; same DADA2 engine with newer official estimator callback, not a full newer-version benchmark',
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}),indent=2)+'\n')
    for r in means:
        if r['blank_mask']=='none':print(r,flush=True)


if __name__=='__main__':main()
