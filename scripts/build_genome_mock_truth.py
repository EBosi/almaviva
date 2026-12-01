#!/usr/bin/env python3
"""Audit all primer-defined amplicons in official v3 bacterial genomes.

No observed sample sequences are used to construct this reference.
"""
import collections
import csv
import hashlib
import json
from pathlib import Path
import zipfile
from build_amplicon_truth import regex_for, reverse_complement

ROOT=Path(__file__).resolve().parents[2]/'analyses/three_platform_mock'
COPIES={'Bacillus_subtilis':10,'Escherichia_coli':7,'Salmonella_enterica':7,
        'Listeria_monocytogenes':6,'Staphylococcus_aureus':6,'Lactobacillus_fermentum':5,
        'Enterococcus_faecalis':4,'Pseudomonas_aeruginosa':4}


def main():
    refs=ROOT/'references';archive=refs/'ZymoBIOMICS.STD.refseq.v3.zip'
    cfg=json.loads((ROOT/'metadata/experiment.json').read_text())['preprocessing_decision']
    forward=regex_for(cfg['forward']);reverse=regex_for(reverse_complement(cfg['reverse']))
    with (refs/'provisional_v3_amplicons.tsv').open() as h:
        supplied={r['sequence'] for r in csv.DictReader(h,delimiter='\t')}
    rows=[];counts=collections.Counter()
    with zipfile.ZipFile(archive) as source:
        for name in sorted(source.namelist()):
            species=Path(name).name.removesuffix('_complete_genome.fna')
            if '/Genomes/' not in name or species not in COPIES:continue
            for record in source.read(name).decode().split('>')[1:]:
                header,*lines=record.splitlines();genome=''.join(lines).upper()
                for strand,seq in [('+',genome),('-',reverse_complement(genome))]:
                    fs=list(forward.finditer(seq));rs=list(reverse.finditer(seq))
                    for f in fs:
                        for r in rs:
                            if not 350<=r.start()-f.end()<=500:continue
                            amp=seq[f.end():r.start()];counts[species]+=1
                            start,end=(f.end(),r.start()) if strand=='+' else (len(genome)-r.start(),len(genome)-f.end())
                            rows.append(dict(source=name,feature_id=f'{species}_16S_genome_{counts[species]}',
                                contig=header,orientation=strand,start_0based=start,end_0based=end,
                                insert_length=len(amp),in_supplied_16S_panel=amp in supplied,sequence=amp))
    assert dict(counts)==COPIES,(counts,COPIES)
    assert {r['insert_length'] for r in rows}=={427,428}
    with zipfile.ZipFile(archive) as source:
        annotations={}
        for species in COPIES:
            name=f'ZymoBIOMICS.STD.refseq.v3/Annotations/{species}_annotation.gff'
            annotations[species]=[line.split('\t') for line in source.read(name).decode().splitlines()
                                  if not line.startswith('#') and '\trRNA\t' in line and '16S' in line]
        for row in rows:
            species=row['feature_id'].split('_16S_')[0]
            hits=[f for f in annotations[species] if len(f)==9 and f[0]==row['contig'] and
                  f[6]==row['orientation'] and int(f[3])-1<=row['start_0based'] and int(f[4])>=row['end_0based']]
            assert len(hits)==1,(row,hits)
            row['annotation_attributes']=hits[0][8]
    with (refs/'genome_v3_amplicons.tsv').open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    sequences={r['sequence'] for r in rows}
    meta=dict(status='provisional lot applicability; independently reconstructed from official genomes',
        archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),source_url='https://zymo-files.s3.amazonaws.com/BioPool/ZymoBIOMICS.STD.refseq.v3.zip',
        construction='exact IUPAC primer matches on both genome strands; primer-exclusive insert window 350–500 bp; no observed sequences used',
        count_validation='49 products across eight species, matching every 16S copy count in manufacturer table 2',
        annotation_validation='Each of the 49 products lies within exactly one same-strand 16S rRNA feature in the supplied GFF annotations',
        gene_copies=dict(counts),unique_amplicons=len(sequences),supplied_panel_unique=len(supplied),
        genome_only_unique=len(sequences-supplied),supplied_only_unique=len(supplied-sequences),
        genome_only_records=[{k:v for k,v in r.items() if k!='sequence'} for r in rows if not r['in_supplied_16S_panel']],
        policy='Use genome-derived panel for primary provisional v3 metrics; retain supplied ssrRNA panel as explicit sensitivity. No recommender or DADA2 parameter changes.',
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (refs/'genome_v3_provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2))


if __name__=='__main__':main()
