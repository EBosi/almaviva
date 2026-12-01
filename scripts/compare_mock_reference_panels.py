#!/usr/bin/env python3
"""Compare exact support by current and legacy manufacturer reference panels.

This does not infer the lot or treat legacy representative genes as all copies.
"""
import csv
import hashlib
import json
from pathlib import Path
import zipfile
from build_amplicon_truth import regex_for, reverse_complement
from almaviva.truth import canonical_sequence

ROOT=Path(__file__).resolve().parents[2]/'analyses/three_platform_mock'


def read(path):
    with path.open() as h:return list(csv.DictReader(h,delimiter='\t'))


def write(path,rows):
    with path.open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)


def main():
    refs=ROOT/'references'
    archive=refs/'ZymoBIOMICS.STD.genomes.ZR160406.zip'
    config=json.loads((ROOT/'metadata/experiment.json').read_text())['preprocessing_decision']
    rf=regex_for(config['forward']);rr=regex_for(reverse_complement(config['reverse']))
    records=[]
    with zipfile.ZipFile(archive) as z:
        for name in sorted(z.namelist()):
            if '/16S-18S/' not in name or not name.endswith('_16S.fasta'):continue
            for record in z.read(name).decode().split('>')[1:]:
                header,*lines=record.splitlines();sequence=''.join(lines).upper()
                matches=[]
                for orientation,s in [('+',sequence),('-',reverse_complement(sequence))]:
                    for f in rf.finditer(s):
                        for r in rr.finditer(s):
                            if f.end()<r.start():matches.append((orientation,s[f.end():r.start()]))
                if len(matches)!=1:raise ValueError(f'{name}:{header}: {len(matches)} amplicons')
                orientation,amplicon=matches[0]
                records.append(dict(source=name,feature_id=header,orientation=orientation,
                                    insert_length=len(amplicon),sequence=amplicon))
    write(refs/'legacy_representative_amplicons.tsv',records)
    current={canonical_sequence(r['sequence']) for r in read(refs/'genome_v3_amplicons.tsv')}
    legacy={canonical_sequence(r['sequence']) for r in records}
    meta=dict(status='alternative reference support, not lot identification',
        source_url='https://s3.amazonaws.com/zymo-files/BioPool/ZymoBIOMICS.STD.genomes.ZR160406.zip',
        source_manual='https://files.zymoresearch.com/protocols/_d6305_d6306_zymobiomics_microbial_community_dna_standard.pdf',
        applicability='manual Appendix C lists this archive for D6305 lot ZRC183430; study lot unknown',
        caution='current set reconstructed from v3 genomes; legacy supplied representative 16S records are not a census of all genomic copies; no legacy abundance truth inferred',
        archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
        legacy_records=len(records),legacy_unique_amplicons=len(legacy),current_unique_amplicons=len(current),
        shared_amplicons=len(current&legacy),legacy_insert_lengths=sorted({r['insert_length'] for r in records}))
    (refs/'legacy_panel_provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
    outputs=[]
    for file in sorted((ROOT/'comparison_v1/dada2').glob('*/*/asvs_by_sample.tsv')):
        if not (file.parent/'COMPLETE').exists():continue
        rows=read(file)
        for sample in [f'Mock{i}' for i in range(1,6)]+['NegCtrl']:
            counts=dict(shared_reads=0,current_only_reads=0,legacy_only_reads=0,neither_reads=0)
            n=0
            for row in rows:
                if row['sample']!=sample:continue
                sequence=canonical_sequence(row['sequence']);count=int(row['abundance']);n+=count
                key=('shared_reads' if sequence in current and sequence in legacy else
                     'current_only_reads' if sequence in current else
                     'legacy_only_reads' if sequence in legacy else 'neither_reads')
                counts[key]+=count
            outputs.append(dict(technology=file.parent.parent.name,method=file.parent.name,sample=sample,
                                nonchim_pairs=n,**counts,
                                current_exact_fraction=(counts['shared_reads']+counts['current_only_reads'])/n if n else 0.,
                                legacy_exact_fraction=(counts['shared_reads']+counts['legacy_only_reads'])/n if n else 0.))
    if outputs:write(ROOT/'comparison_v1/reference_panel_support.tsv',outputs)
    print(json.dumps(meta,indent=2))


if __name__=='__main__':main()
