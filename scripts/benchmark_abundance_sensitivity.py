#!/usr/bin/env python3
"""Symmetric post-DADA2 abundance sensitivity; no recommender tuning or rerun."""
import collections
import csv
import hashlib
import itertools
import json
from pathlib import Path

from almaviva.truth import ExpectedFeature, ObservedFeature, canonical_sequence, evaluate_truth

ROOT=Path(__file__).resolve().parents[2]/'analyses/three_platform_mock'
RUN=ROOT/'comparison_v1'
OUT=RUN/'abundance_sensitivity_v1'
TECHS=('AVITI','MiSeq','NextSeq')
METHODS=('almaviva','figaro')
# Explicit exploratory grid, common to all methods and platforms. Relative
# abundance denominator is the sample's pre-postfilter nonchimeric count.
POLICIES=[('none',0)]+[('minimum_count',n) for n in (2,5,10,20,50,100)]+[
    ('minimum_fraction',f) for f in (0.000004,0.00001,0.00002,0.00005,0.0001,0.001)]


def read(path):
    with path.open() as handle:return list(csv.DictReader(handle,delimiter='\t'))


def write(path,rows):
    with path.open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)


def retain(count,total,policy,value):
    if policy=='none':return count>0
    if policy=='minimum_count':return count>=value
    if policy=='minimum_fraction':return total>0 and count>=value*total
    raise ValueError(policy)


def main():
    OUT.mkdir(exist_ok=False)
    expected=[ExpectedFeature(r['feature_id'],r['sequence'],float(r['expected_abundance']),r['taxonomy'])
              for r in read(RUN/'summary/provisional_expected_features.tsv')]
    expected_sequences={canonical_sequence(e.sequence) for e in expected}
    rows=[];source_paths=[RUN/'summary/provisional_expected_features.tsv',RUN/'summary/per_sample_metrics.tsv']
    for tech,method in itertools.product(TECHS,METHODS):
        path=RUN/'dada2'/tech/method/'asvs_by_sample.tsv';source_paths.append(path)
        observations=collections.defaultdict(collections.Counter)
        for r in read(path):observations[r['sample']][canonical_sequence(r['sequence'])]+=int(r['abundance'])
        for sample in [f'Mock{i}' for i in range(1,6)]+['NegCtrl']:
            counts=observations[sample];total=sum(counts.values())
            for policy,value in POLICIES:
                selected={s:n for s,n in counts.items() if retain(n,total,policy,value)}
                metrics,_=evaluate_truth(expected,[ObservedFeature(s,n) for s,n in selected.items()])
                remaining=sum(selected.values())
                rows.append(dict(technology=tech,method=method,sample=sample,
                    role='control' if sample=='NegCtrl' else 'sample',policy=policy,threshold=value,
                    threshold_percent=value*100 if policy=='minimum_fraction' else None,
                    prefilter_pairs=total,postfilter_pairs=remaining,
                    retained_pair_fraction=remaining/total if total else 0.,
                    removed_expected_pairs=sum(n for s,n in counts.items() if s in expected_sequences and s not in selected),
                    unmatched_pairs_remaining=sum(n for s,n in selected.items() if s not in expected_sequences),**metrics))
    write(OUT/'per_sample_metrics.tsv',rows)
    # The no-filter row must reproduce the frozen benchmark exactly.
    baseline={(r['technology'],r['method'],r['sample']):r for r in read(RUN/'summary/per_sample_metrics.tsv')}
    for r in rows:
        if r['policy']=='none':
            b=baseline[r['technology'],r['method'],r['sample']]
            for key in ('tp','fp','fn','f1','bray_curtis'):
                assert abs(float(r[key])-float(b[key]))<1e-12,(r,key)
    means=[]
    for tech,method,(policy,value) in itertools.product(TECHS,METHODS,POLICIES):
        subset=[r for r in rows if r['technology']==tech and r['method']==method and r['role']=='sample'
                and r['policy']==policy and r['threshold']==value]
        assert len(subset)==5
        means.append(dict(technology=tech,method=method,policy=policy,threshold=value,
            threshold_percent=value*100 if policy=='minimum_fraction' else None,
            **{f'mean_{k}':sum(float(r[k]) for r in subset)/5 for k in
               ('precision','recall','f1','bray_curtis','retained_pair_fraction','observed_asvs','removed_expected_pairs')}))
    write(OUT/'mean_metrics.tsv',means)
    meta=dict(status='complete',analysis='exploratory postfilter sensitivity; all grid points reported; no optimized threshold selected',
        scope='Mock samples summarized; controls separate. Genomic v3 truth remains provisional.',
        policies=POLICIES,threshold_rule='inclusive >=; per sample, before postfilter renormalization; canonical identical/RC observations summed first',
        relative_abundance_denominator='all nonchimeric pairs in that sample BEFORE abundance filtering; held fixed across thresholds',
        truth_policy='all 12 expected amplicons retained in denominator; dropping expected observed features incurs false negatives',
        composition_policy='postfilter observations renormalized by evaluate_truth; removed counts reported independently',
        caution='Not an exact reproduction of published studies with global mean-abundance filters, other matching rules, other truth sets or rarefaction.',
        source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_paths},
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (OUT/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(11,3.6),sharey=True)
    for ax,tech in zip(axes,TECHS):
        for method,color in [('almaviva','#0072B2'),('figaro','#D55E00')]:
            subset=[r for r in means if r['technology']==tech and r['method']==method and r['policy']=='minimum_fraction']
            ax.plot([r['threshold_percent'] for r in subset],[r['mean_f1'] for r in subset],'-o',label=method,color=color)
            b=next(r for r in means if r['technology']==tech and r['method']==method and r['policy']=='none')
            ax.axhline(b['mean_f1'],color=color,ls=':',alpha=.6)
        ax.set_xscale('log');ax.set_xlabel('Minimum relative abundance (%)');ax.set_title(tech);ax.set_ylim(.5,1.02)
    axes[0].set_ylabel('Mean exact-reference F1 (provisional)');axes[0].legend()
    fig.tight_layout();fig.savefig(OUT/'abundance_sensitivity.png',dpi=180);fig.savefig(OUT/'abundance_sensitivity.pdf');plt.close(fig)
    for tech in TECHS:
        for policy,value in [('none',0),('minimum_count',10),('minimum_fraction',.0001),('minimum_fraction',.001)]:
            subset=[r for r in means if r['technology']==tech and r['policy']==policy and r['threshold']==value]
            print(tech,policy,value,[(r['method'],round(r['mean_f1'],4),round(r['mean_recall'],4),round(r['mean_retained_pair_fraction'],6)) for r in subset])


if __name__=='__main__':main()
