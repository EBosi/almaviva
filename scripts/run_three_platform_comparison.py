#!/usr/bin/env python3
"""Frozen common-input comparison, sequential jobs, <=2 analysis workers."""
import collections
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
STUDY = ROOT / "analyses/three_platform_mock"
OUT = STUDY / "comparison_v1"
SCRIPTS = ROOT / "almaviva/scripts"
ENV = dict(os.environ, PYTHONPATH=str(ROOT/"almaviva/src"),
           PYTHONDONTWRITEBYTECODE="1", MPLCONFIGDIR="/tmp/almaviva_benchmark_mpl",
           OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="2", MKL_NUM_THREADS="1")


def save(path, obj):
    path.write_text(json.dumps(obj,indent=2)+"\n")


def normalize_pair(raw, dest, sample, lengths):
    def records(handle):
        while True:
            h=handle.readline()
            if not h: return
            s,p,q=(handle.readline() for _ in range(3))
            if not h.startswith('@') or not p.startswith('+') or len(s.rstrip())!=len(q.rstrip()) or not q:
                raise ValueError('Malformed FASTQ')
            yield h,s,p,q
    total=kept=0
    with gzip.open(raw/f'{sample}_R1.fastq.gz','rt') as f, gzip.open(raw/f'{sample}_R2.fastq.gz','rt') as r, \
         gzip.open(dest/f'{sample}_R1.fastq.gz','wt',compresslevel=1) as fo, \
         gzip.open(dest/f'{sample}_R2.fastq.gz','wt',compresslevel=1) as ro:
        for first,second in zip(records(f),records(r),strict=True):
            ids=[x[0].split()[0].removesuffix('/1').removesuffix('/2') for x in (first,second)]
            if ids[0]!=ids[1]: raise ValueError('Unmatched pair IDs')
            total+=1
            if any(len(x[1].rstrip())<n for x,n in zip((first,second),lengths)): continue
            kept+=1
            for x,n,out in zip((first,second),lengths,(fo,ro)):
                out.write(x[0]+x[1].rstrip()[:n]+'\n'+x[2]+x[3].rstrip()[:n]+'\n')
    return {'input':total,'output':kept}


def main():
    OUT.mkdir(exist_ok=False)
    logs=OUT/"logs"; logs.mkdir()
    upstream=STUDY/"figaro_upstream"
    meta=dict(status="running",started=time.time(),reference_status="provisional v3; lot unknown",
              insert_length=428,min_overlap=20,threads=2,jobs=1,
              figaro_commit=subprocess.check_output(["git","-C",str(upstream),"rev-parse","HEAD"],text=True).strip(),
              normalization="crop to modal directional lengths in first 10000 reads per mock; discard shorter pairs; no quality filter",
              source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in list((ROOT/"almaviva/src/almaviva").glob("*.py"))+
                             [Path(__file__),SCRIPTS/"run_three_platform_dada2.R",SCRIPTS/"figaro_two_cores.py"]},
              commands=[])
    save(OUT/"provenance.json",meta)

    def run(label,cmd,stdout=None):
        print(label,flush=True);start=time.time()
        with (stdout or logs/f"{label}.stdout").open("w") as out,(logs/f"{label}.stderr").open("w") as err:
            result=subprocess.run([str(x) for x in cmd],env=ENV,stdout=out,stderr=err)
        meta['commands'].append(dict(label=label,argv=[str(x) for x in cmd],returncode=result.returncode,seconds=time.time()-start))
        if result.returncode: meta['status']='failed'
        save(OUT/"provenance.json",meta)
        if result.returncode: raise RuntimeError(f"{label}: see logs")

    normalizations=[];parameters=[]
    for tech in ("AVITI","MiSeq","NextSeq"):
        raw=STUDY/"preprocess_v1/trimmed"/tech
        dest=OUT/"common_inputs"/tech;dest.mkdir(parents=True)
        tune=OUT/"selection_inputs"/tech;tune.mkdir(parents=True)
        lengths=[]
        for direction in (1,2):
            counts=collections.Counter()
            for sample in range(1,6):
                with gzip.open(raw/f"Mock{sample}_R{direction}.fastq.gz","rt") as handle:
                    for _ in range(10000):
                        header=handle.readline()
                        if not header: break
                        sequence=handle.readline().strip();handle.readline();handle.readline()
                        counts[len(sequence)]+=1
            lengths.append(max(counts,key=lambda x:(counts[x],x)))
            save(OUT/f"{tech}_R{direction}_pilot_lengths.json",dict(counts))
        for sample in [f"Mock{i}" for i in range(1,6)]+["NegCtrl"]:
            print(f'normalize_{tech}_{sample}',flush=True)
            data=normalize_pair(raw,dest,sample,lengths)
            save(logs/f"normalize_{tech}_{sample}.json",data)
            normalizations.append(dict(technology=tech,sample=sample,length_F=lengths[0],length_R=lengths[1],
                                       input_pairs=data['input'],output_pairs=data['output']))
            if sample != "NegCtrl":
                for direction in (1,2):
                    (tune/f"{sample}_R{direction}.fastq.gz").symlink_to(dest/f"{sample}_R{direction}.fastq.gz")
        save(OUT/"normalization.json",normalizations)
        aout=OUT/f"{tech}_almaviva.json"
        run(f"select_{tech}_almaviva",[sys.executable,"-m","almaviva.cli","recommend","-i",tune,
            "--primers-already-trimmed","--quality-encoding","phred33","--quality-profile-type",
            "aviti" if tech=="AVITI" else "illumina_standard","--search-mode","empirical-pareto",
            "--retention-model","empirical","--sample-pairs","2000","--pair-sampling","reservoir",
            "--sampling-seed","42","--amplicon-length","428","--minimum-overlap","20","--no-plot-report","--json"],aout)
        data=json.loads(aout.read_text())
        if data['selection']['status']!='selected': raise RuntimeError(f"No selection for {tech}")
        chosen=next(r for r in data['recommendations'] if r['mode']==data['selection']['selected_mode'])
        parameters.append(dict(technology=tech,method="almaviva",truncF=chosen['forward_trim'],truncR=chosen['reverse_trim'],
                               eeF=chosen['forward_max_expected_error'],eeR=chosen['reverse_max_expected_error']))
        fout=OUT/f"{tech}_figaro";fout.mkdir()
        run(f"select_{tech}_figaro",["/home/ebosi/miniconda3/envs/ampwrap/bin/python",SCRIPTS/"figaro_two_cores.py",
            upstream/"figaro/figaro.py","-i",tune,"-o",fout,"-a","428","-f","0","-r","0","-m","20","-l",logs/f"{tech}_figaro.log"])
        chosen=json.loads((fout/"trimParameters.json").read_text())[0]
        parameters.append(dict(technology=tech,method="figaro",truncF=chosen['trimPosition'][0],truncR=chosen['trimPosition'][1],
                               eeF=chosen['maxExpectedError'][0],eeR=chosen['maxExpectedError'][1]))
        save(OUT/"selected_parameters.json",parameters)
    for p in parameters:
        tech,method=p['technology'],p['method']
        if p['truncF']+p['truncR']<448: raise ValueError("Insufficient predicted overlap")
        run(f"dada2_{tech}_{method}",["Rscript",SCRIPTS/"run_three_platform_dada2.R",OUT/"common_inputs"/tech,
            OUT/"dada2"/tech/method,p['truncF'],p['truncR'],p['eeF'],p['eeR']])
    meta['status']='complete';meta['finished']=time.time();save(OUT/"provenance.json",meta)


if __name__ == "__main__":
    main()
