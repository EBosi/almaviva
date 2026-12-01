#!/usr/bin/env python3
"""Quality alphabet, uniform full-file sampling, and filter-cause audit.

Does not recalibrate qualities or rerun denoising. Counts all common-input
qualities and samples 10,000 paired records uniformly per mock for diagnostics.
"""
import collections
import csv
import gzip
import hashlib
import itertools
import json
import random
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2] / 'analyses/three_platform_mock'
RUN = ROOT / 'comparison_v1'
OUT = ROOT / 'quality_binning_audit_v1'


def read(path):
    with path.open() as h:
        return list(csv.DictReader(h, delimiter='\t'))


def write(path, rows):
    with path.open('w') as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)


def record(h):
    head = h.readline()
    if not head:
        return None
    seq = h.readline().strip(); plus = h.readline(); qual = h.readline().strip()
    assert head.startswith(b'@') and plus.startswith(b'+') and len(seq) == len(qual)
    return head.split()[0].removesuffix(b'/1').removesuffix(b'/2'), seq, qual


def main():
    OUT.mkdir(exist_ok=False)
    params = json.loads((RUN / 'selected_parameters.json').read_text())
    norm = {(r['technology'], r['sample']): r['output_pairs']
            for r in json.loads((RUN / 'normalization.json').read_text())}
    hist_rows, diag_rows, stage_rows, raw_rows = [], [], [], []
    # Small raw-file pilot establishes that quality levels precede preprocessing.
    for row in read(ROOT / 'metadata/raw_manifest.tsv'):
        hist = collections.Counter(); n = 0
        with gzip.open(row['path'], 'rb') as h:
            for _ in range(10000):
                rec = record(h)
                if rec is None: break
                hist.update(rec[2]); n += 1
        for q, count in sorted(hist.items()):
            raw_rows.append(dict(technology=row['technology'], sample=row['sample'],
                direction=row['direction'], reads_sampled=n, sampling='first_10000_not_representative_of_frequencies',
                q=q-33, count=count))
    write(OUT / 'raw_quality_alphabet_pilot.tsv', raw_rows)
    for tech, sample in itertools.product(('AVITI','MiSeq','NextSeq'), (f'Mock{i}' for i in range(1,6))):
        expected_n = norm[tech, sample]
        indices = set(random.Random(42).sample(range(expected_n), min(10000, expected_n)))
        selected = []; hist = [np.zeros(256, dtype=np.int64), np.zeros(256, dtype=np.int64)]
        buffers = [[], []]
        with gzip.open(RUN/'common_inputs'/tech/f'{sample}_R1.fastq.gz','rb') as f, \
             gzip.open(RUN/'common_inputs'/tech/f'{sample}_R2.fastq.gz','rb') as r:
            n = 0
            while True:
                a,b = record(f), record(r)
                if a is None or b is None:
                    assert a is None and b is None
                    break
                assert a[0] == b[0]
                for d,rec in enumerate((a,b)): buffers[d].append(rec[2])
                if n in indices: selected.append((a,b))
                n += 1
                if n % 2000 == 0:
                    for d in (0,1):
                        hist[d] += np.bincount(np.frombuffer(b''.join(buffers[d]),dtype=np.uint8),minlength=256)
                        buffers[d].clear()
            for d in (0,1):
                hist[d] += np.bincount(np.frombuffer(b''.join(buffers[d]),dtype=np.uint8),minlength=256)
        assert n == expected_n and len(selected) == len(indices)
        for d in (0,1):
            for q in np.flatnonzero(hist[d]):
                hist_rows.append(dict(technology=tech,sample=sample,direction=d+1,reads_scanned=n,
                    q=int(q)-33,count=int(hist[d][q])))
        for p in [x for x in params if x['technology']==tech]:
            counts=collections.Counter(); ee_values=[[],[]]
            for pair in selected:
                failures=[]
                for d,rec in enumerate(pair):
                    length=p['truncF' if d==0 else 'truncR']; maxee=p['eeF' if d==0 else 'eeR']
                    seq=rec[1][:length]; q=np.frombuffer(rec[2][:length],dtype=np.uint8).astype(int)-33
                    ee=float(np.power(10.,-q/10.).sum()); ee_values[d].append(ee)
                    failures.append(dict(short=len(seq)<length,lowq=bool(np.any(q<=2)),
                                         ambiguous=any(b not in b'ACGT' for b in seq),ee=ee>maxee))
                fail={k:any(x[k] for x in failures) for k in failures[0]}
                counts['pass']+=not any(fail.values())
                for k,v in fail.items():counts['fail_'+k]+=v
                # Mutually exclusive attribution order; overlaps also retained above.
                category=next((k for k in ('short','lowq','ambiguous','ee') if fail[k]),'pass')
                counts['exclusive_'+category]+=1
                counts['pass_if_maxEE_disabled']+=not any(fail[k] for k in ('short','lowq','ambiguous'))
                counts['pass_if_truncQ_disabled']+=not any(fail[k] for k in ('short','ambiguous','ee'))
            track=next(x for x in read(RUN/'dada2'/tech/p['method']/'tracking.tsv') if x['sample']==sample)
            diag_rows.append(dict(technology=tech,method=p['method'],sample=sample,sampled_pairs=len(selected),
                observed_filter_fraction=int(track['filtered_pairs'])/int(track['input_pairs']),
                **{k:counts[k]/len(selected) for k in ('pass','fail_short','fail_lowq','fail_ambiguous','fail_ee',
                'exclusive_short','exclusive_lowq','exclusive_ambiguous','exclusive_ee','exclusive_pass',
                'pass_if_maxEE_disabled','pass_if_truncQ_disabled')},
                **{f'ee_{d+1}_p{q}':float(np.percentile(ee_values[d],q)) for d in (0,1) for q in (50,90,95,99)}))
            inp=int(track['input_pairs']); filt=int(track['filtered_pairs']); merged=int(track['merged_pairs']); clean=int(track['nonchim_pairs'])
            stage_rows.append(dict(technology=tech,method=p['method'],sample=sample,input_pairs=inp,
                filter_loss=(inp-filt)/inp,postfilter_to_merge_loss=(filt-merged)/inp,
                chimera_loss=(merged-clean)/inp,retained_fraction=clean/inp))
        print(tech,sample,'complete',n,flush=True)
    write(OUT/'common_input_quality_histograms.tsv',hist_rows)
    write(OUT/'filter_failure_diagnostics.tsv',diag_rows)
    write(OUT/'stage_loss_fractions.tsv',stage_rows)
    (OUT/'provenance.json').write_text(json.dumps(dict(status='complete',seed=42,
        sampling='10000 unique pair indices sampled uniformly from each complete common-input mock; raw alphabet prefix pilot separate',
        quality_counts='all bases of all common-input mocks, Phred33; no controls in common-input summary',
        filter_diagnostics='sampled explanations of frozen thresholds, not recommendations to disable filters; failure categories overlap except exclusive columns',
        counterfactual='Predicted FILTER retention only; not accuracy, denoising or final yield',
        source_parameters=json.loads((RUN/'selected_parameters.json').read_text()),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2)+'\n')


if __name__=='__main__':main()
