#!/usr/bin/env python3
"""Report common-input benchmark with explicitly provisional v3 truth."""
import collections
import csv
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from almaviva.truth import ExpectedFeature, ObservedFeature, evaluate_truth, canonical_sequence, COMP

ROOT=Path(__file__).resolve().parents[2]/"analyses/three_platform_mock"
RUN=ROOT/"comparison_v1"
OUT=RUN/"summary"
TECHS=("AVITI","MiSeq","NextSeq")
METHODS=("almaviva","figaro")
# Manufacturer manual v1.2.0, table 1, 16S-only column; not genomic DNA %.
WEIGHTS={'Pseudomonas_aeruginosa':4.2,'Escherichia_coli':10.1,
 'Salmonella_enterica':10.4,'Lactobacillus_fermentum':18.4,
 'Enterococcus_faecalis':9.9,'Staphylococcus_aureus':15.5,
 'Listeria_monocytogenes':14.1,'Bacillus_subtilis':17.4}


def read(path):
    with path.open() as handle:return list(csv.DictReader(handle,delimiter='\t'))


def write(path,rows):
    with path.open('w') as handle:
        w=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)


def interval(a,b,paired):
    # Percentile bootstrap, exploratory with n=5; never treats resamples as replicates.
    rng=np.random.default_rng(42)
    idx=rng.integers(0,len(a),size=(10000,len(a)))
    jdx=idx if paired else rng.integers(0,len(b),size=(10000,len(b)))
    dist=a[idx].mean(axis=1)-b[jdx].mean(axis=1)
    return [float(x) for x in np.quantile(dist,[.025,.975])]


def main():
    assert json.loads((RUN/'provenance.json').read_text())['status']=='complete'
    OUT.mkdir(exist_ok=False)
    ref=read(ROOT/'references/genome_v3_amplicons.tsv')
    ncopy=collections.Counter(r['feature_id'].split('_16S_')[0] for r in ref)
    assert set(ncopy)==set(WEIGHTS)
    expected=[ExpectedFeature(f"{r['feature_id']}|record_{index}",r['sequence'],
               WEIGHTS[r['feature_id'].split('_16S_')[0]]/ncopy[r['feature_id'].split('_16S_')[0]],
               r['feature_id'].split('_16S_')[0]) for index,r in enumerate(ref,1)]
    write(OUT/'provisional_expected_features.tsv',[
        dict(feature_id=e.feature_id,sequence=e.sequence,expected_abundance=e.expected_abundance,taxonomy=e.taxonomy)
        for e in expected])
    norm={(r['technology'],r['sample']):r for r in json.loads((RUN/'normalization.json').read_text())}
    raw={(r['technology'],r['sample']):r for r in read(ROOT/'preprocess_v1/preprocessing_summary.tsv')}
    supplied=read(ROOT/'references/provisional_v3_amplicons.tsv')
    supplied_counts=collections.Counter(r['feature_id'].split('_16S_')[0] for r in supplied)
    supplied_expected=[ExpectedFeature(f"{r['feature_id']}|record_{i}",r['sequence'],
        WEIGHTS[r['feature_id'].split('_16S_')[0]]/supplied_counts[r['feature_id'].split('_16S_')[0]])
        for i,r in enumerate(supplied,1)]
    allmetrics=[];abundances=[];control_rows=[];extra_diagnostics=[];panel_sensitivity=[]
    reference_taxa=collections.defaultdict(set)
    for e in expected:reference_taxa[canonical_sequence(e.sequence)].add(e.taxonomy)
    for tech,method in itertools.product(TECHS,METHODS):
        base=RUN/'dada2'/tech/method
        assert (base/'COMPLETE').is_file()
        observed=read(base/'asvs_by_sample.tsv')
        mock_seqs={canonical_sequence(r['sequence']) for r in observed if r['sample']!='NegCtrl'}
        for track in read(base/'tracking.tsv'):
            s=track['sample'];obs=[ObservedFeature(r['sequence'],float(r['abundance'])) for r in observed if r['sample']==s]
            metrics,composition=evaluate_truth(expected,obs)
            alternate,_=evaluate_truth(supplied_expected,obs)
            panel_sensitivity.append(dict(technology=tech,method=method,sample=s,reference='supplied_ssrRNA_v3_10_amplicons',**alternate))
            panel_sensitivity.append(dict(technology=tech,method=method,sample=s,reference='genomes_v3_12_amplicons',**metrics))
            result=dict(technology=tech,method=method,sample=s,role=track['role'],
                        **{k:int(v) for k,v in track.items() if k not in ('sample','role')},
                        raw_pairs=int(raw[tech,s]['raw_pairs']),primer_trimmed_pairs=norm[tech,s]['input_pairs'],
                        common_pairs=norm[tech,s]['output_pairs'],**metrics)
            assert result['input_pairs']==result['common_pairs']
            for label,denominator in [('common',result['common_pairs']),('raw',result['raw_pairs'])]:
                result[f'nonchim_fraction_of_{label}']=result['nonchim_pairs']/denominator if denominator else 0.
            result['filtered_fraction_of_common']=result['filtered_pairs']/result['common_pairs'] if result['common_pairs'] else 0.
            result['expected_read_fraction']=sum(r['observed_fraction'] for r in composition if r['kind']=='expected')
            result['recovered_species_exact']=len({r['taxonomy'] for r in composition if r['kind']=='expected' and r['observed_fraction']>0})
            allmetrics.append(result)
            for o in obs:
                seq=canonical_sequence(o.sequence)
                if seq in reference_taxa:continue
                distances=[]
                for refseq,taxa in reference_taxa.items():
                    if len(seq)!=len(refseq):continue
                    for oriented in (seq,seq.translate(COMP)[::-1]):
                        positions=[i+1 for i,(a,b) in enumerate(zip(oriented,refseq)) if a!=b]
                        distances.append((len(positions),','.join(sorted(taxa)),positions))
                best=min((d[0] for d in distances),default=None)
                matches=[d for d in distances if d[0]==best]
                extra_diagnostics.append(dict(technology=tech,method=method,sample=s,
                    sequence=seq,sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),abundance=o.abundance,
                    fraction=o.abundance/result['nonchim_pairs'] if result['nonchim_pairs'] else 0.,
                    length=len(seq),min_same_length_substitutions=best,
                    nearest_reference_taxa='; '.join(sorted({d[1] for d in matches})),
                    mismatch_positions_in_reference_orientation=json.dumps([d[2] for d in matches]),
                    interpretation='diagnostic nearest reference only; not an error or taxonomic assignment'))
            for row in composition:
                abundances.append(dict(technology=tech,method=method,sample=s,
                                  **{**row,'feature_ids':json.dumps(row['feature_ids'])}))
            if s=='NegCtrl':
                total=sum(o.abundance for o in obs)
                shared=sum(o.abundance for o in obs if canonical_sequence(o.sequence) in mock_seqs)
                control_rows.append(dict(technology=tech,method=method,raw_pairs=result['raw_pairs'],
                    common_pairs=result['common_pairs'],nonchim_pairs=total,asvs=len(obs),
                    reads_shared_with_mocks=shared,shared_fraction=shared/total if total else None,
                    expected_read_fraction=result['expected_read_fraction']))
    write(OUT/'per_sample_metrics.tsv',allmetrics)
    write(OUT/'composition.tsv',abundances)
    write(OUT/'negative_controls.tsv',control_rows)
    write(OUT/'reference_panel_metrics.tsv',panel_sensitivity)
    if extra_diagnostics:write(OUT/'extra_sequence_diagnostics.tsv',extra_diagnostics)
    write(OUT/'normalization.tsv',list(norm.values()))
    write(OUT/'selected_parameters.tsv',json.loads((RUN/'selected_parameters.json').read_text()))
    calibration=[]
    for tech in TECHS:
        recommendations=json.loads((RUN/f'{tech}_almaviva.json').read_text())
        selected=next(r for r in recommendations['recommendations'] if r['mode']==recommendations['selection']['selected_mode'])
        for sample,estimate in selected['diagnostics']['robustness']['samples'].items():
            name=sample.split('_R')[0]
            measured=next(r['filtered_fraction_of_common'] for r in allmetrics if r['technology']==tech and r['method']=='almaviva' and r['sample']==name)
            calibration.append(dict(technology=tech,sample=name,sampled_pairs=estimate['sampled_pairs'],
                predicted_filter_retention=estimate['fraction'],measured_filter_retention=measured,
                prediction_minus_measurement=estimate['fraction']-measured))
    write(OUT/'filter_retention_calibration.tsv',calibration)
    # Conditional depth diagnostic on the inferred ASV tables. This does not
    # rerun denoising and cannot remove depth effects on inference itself.
    depth=min(r['nonchim_pairs'] for r in allmetrics if r['role']=='sample')
    rarefaction=[]
    if depth>0:
        rng=np.random.default_rng(42)
        for tech,method in itertools.product(TECHS,METHODS):
            observed=read(RUN/'dada2'/tech/method/'asvs_by_sample.tsv')
            for s in [f'Mock{i}' for i in range(1,6)]:
                features=[r for r in observed if r['sample']==s]
                counts=np.array([int(r['abundance']) for r in features],dtype=np.int64)
                values=collections.defaultdict(list)
                for _ in range(100):
                    draw=rng.multivariate_hypergeometric(counts,depth)
                    met,_=evaluate_truth(expected,[ObservedFeature(r['sequence'],int(n)) for r,n in zip(features,draw) if n])
                    for k in ('precision','recall','f1','bray_curtis','observed_asvs'):values[k].append(met[k])
                for k,v in values.items():
                    rarefaction.append(dict(technology=tech,method=method,sample=s,depth=depth,
                        draws=100,metric=k,mean=float(np.mean(v)),resampling_p025=float(np.quantile(v,.025)),
                        resampling_p975=float(np.quantile(v,.975))))
        write(OUT/'asv_depth_sensitivity.tsv',rarefaction)
    metrics=('nonchim_fraction_of_common','nonchim_fraction_of_raw','recall','precision','f1','bray_curtis','expected_read_fraction')
    comparisons=[]
    def vector(tech,method,metric):
        return np.array([next(r[metric] for r in allmetrics if r['technology']==tech and r['method']==method and r['sample']==f'Mock{i}') for i in range(1,6)])
    for metric in metrics:
        for tech in TECHS:
            a,b=vector(tech,'almaviva',metric),vector(tech,'figaro',metric)
            lo,hi=interval(a,b,True)
            comparisons.append(dict(comparison='method',metric=metric,stratum=tech,A='almaviva',B='figaro',
                scenario='same_input_paired',mean_A=float(a.mean()),mean_B=float(b.mean()),difference_A_minus_B=float((a-b).mean()),bootstrap_low=lo,bootstrap_high=hi))
        for method in METHODS:
            for ta,tb in itertools.combinations(TECHS,2):
                a,b=vector(ta,method,metric),vector(tb,method,metric)
                for paired in (True,False):
                    lo,hi=interval(a,b,paired)
                    comparisons.append(dict(comparison='platform',metric=metric,stratum=method,A=ta,B=tb,
                        scenario='assumed_shared_libraries' if paired else 'assumed_independent_libraries',
                        mean_A=float(a.mean()),mean_B=float(b.mean()),difference_A_minus_B=float(a.mean()-b.mean()),bootstrap_low=lo,bootstrap_high=hi))
    write(OUT/'sensitivity_comparisons.tsv',comparisons)
    manifest=dict(reference_status='provisional; lot unknown',truth='exact canonical amplicon match; extras are unmatched reference sequences, not proven sequencing errors',
       abundance_source='https://files.zymoresearch.com/protocols/_d6305_d6306_zymobiomics_microbial_community_dna_standard.pdf',
       abundance_table='v1.2.0 Table 1, 16S only, divided equally among reference gene copies within each species',
       reference_identifiers='source record ordinal appended to each header; genome-based primary reference. Supplied ssrRNA sensitivity retains duplicate Salmonella header records with distinct ordinals.',
       bootstrap='10000 percentile replicates, seed42; n=5; exploratory conditional on dependence assumptions; no p-value-based scenario selection',
       asv_depth_sensitivity=dict(depth=depth,draws=100,seed=42,status='complete' if depth>0 else 'not possible: an empty mock output',
           scope='without-replacement rarefaction of inferred ASV counts, not a raw-input depth-controlled rerun; intervals describe Monte Carlo draws, not biological confidence'),
       input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in
           [ROOT/'references/genome_v3_amplicons.tsv',ROOT/'references/provisional_v3_amplicons.tsv',RUN/'selected_parameters.json']+
           list((RUN/'dada2').glob('*/*/asvs_by_sample.tsv'))+list((RUN/'dada2').glob('*/*/tracking.tsv'))},
       script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (OUT/'provenance.json').write_text(json.dumps(manifest,indent=2)+'\n')
    lines=['# Confronto preliminare Almaviva–FIGARO e piattaforme','','Reference Zymo v3 provvisoria: lotto non confermato. Cinque mock per tecnologia, controlli separati.','',
           '| Tecnologia | Metodo | Coppie non chimeriche / input comune, media % | Recall esatta media | Precisione esatta media | Bray–Curtis medio | Letture con match esatto, % |',
           '|---|---|---:|---:|---:|---:|---:|']
    for tech,method in itertools.product(TECHS,METHODS):
        vals=[vector(tech,method,k).mean() for k in ('nonchim_fraction_of_common','recall','precision','bray_curtis','expected_read_fraction')]
        lines.append(f'| {tech} | {method} | {100*vals[0]:.2f} | {vals[1]:.3f} | {vals[2]:.3f} | {vals[3]:.3f} | {100*vals[4]:.3f} |')
    lines+=['','## Interpretazione e limiti','',
       'Le metriche esatte sono condizionate alla reference v3: una sequenza non corrispondente non è automaticamente un errore del metodo. La composizione attesa usa la colonna 16S del produttore, con distribuzione uniforme sulle copie geniche di ciascuna specie. Le discrepanze comprendono possibili effetti di PCR, lotto e calibrazione della qualità.',
       '', 'La valutazione primaria provvisoria usa 12 ampliconi distinti estratti dai genomi ufficiali v3, con 49 copie geniche e conteggi per specie concordanti con il manuale. Il file 16S fornito nello stesso archivio rappresenta solo 10 di questi ampliconi: mancano varianti presenti nei genomi di E. coli e S. aureus. Entrambe le valutazioni sono conservate in reference_panel_metrics.tsv; la correzione riguarda la reference, senza cambiare parametri o output DADA2. Anche l’applicabilità dei genomi v3 resta condizionata al lotto ignoto.',
       '', 'Precisione e F1 contano le sequenze distinte senza soglia di abbondanza: numerosi extra rari possono abbassarle anche quando quasi tutte le letture corrispondono alla reference. La frazione di letture con match esatto e il numero di specie attese recuperate sono quindi riportati separatamente, senza eliminare gli extra a posteriori.',
       '', 'La resa è riportata sia rispetto agli input comuni sia rispetto ai FASTQ originali. I metodi ricevono gli stessi file e vengono confrontati per replica. Per ogni piattaforma sono utilizzati error models DADA2 appresi dai mock del rispettivo metodo; i controlli non contribuiscono all’apprendimento né alle chiamate di chimere dei mock. Nessuna sottrazione automatica della contaminazione.',
       '', 'Le differenze tra piattaforme sono analizzate sotto entrambe le ipotesi sulle librerie in sensitivity_comparisons.tsv. La differenza media resta identica; cambia l’incertezza associata alla dipendenza. Gli intervalli bootstrap al 95% sono esplorativi con cinque repliche, non una prova del disegno sperimentale. Entrambe le ipotesi restano non verificate; nessuna selezione dello scenario dai risultati.',
       '', 'Questa analisi usa tutta la profondità disponibile dopo normalizzazione. Un confronto a profondità comune e la sensibilità alla reference restano necessari prima di conclusioni generalizzabili sulle tecnologie. Le repliche non sono run indipendenti documentate.',
       '', f'Come diagnostica aggiuntiva, le tabelle ASV sono rarefatte a {depth} coppie non chimeriche per campione, con 100 estrazioni senza rimpiazzo e seed 42 (se depth > 0). Gli intervalli descrivono queste estrazioni, non repliche biologiche. Questa sensibilità alla profondità osservata non sostituisce una riesecuzione a profondità di input comune: non corregge gli effetti della profondità su denoising e apprendimento degli errori.',
       '', '## Artefatti','',
       '- per_sample_metrics.tsv: rese, ASV e metriche esatte per replica e controllo.',
       '- sensitivity_comparisons.tsv: confronti metodi appaiati e piattaforme nei due scenari.',
       '- negative_controls.tsv: sequenze del controllo condivise con mock e reference.',
       '- filter_retention_calibration.tsv: retention campionata Almaviva rispetto al filtro DADA2 completo; controllo descrittivo, non un test indipendente dalla selezione.',
       '- asv_depth_sensitivity.tsv: metriche condizionate alla rarefazione delle tabelle ASV, se tutti i mock producono sequenze.',
       '- composition.tsv: abbondanze attese/osservate sull’unione, inclusi gli extra.',
       '- extra_sequence_diagnostics.tsv: differenze per sostituzione rispetto alla reference di pari lunghezza; nessuna riassegnazione delle metriche primarie.',
       '- reference_panel_metrics.tsv: sensibilità ai pannelli genomico e 16S distribuiti nello stesso archivio ufficiale.',
       '- comparison.png e comparison.pdf: dati per replica, senza controlli.',
       '- ../selected_parameters.json, ../normalization.json e ../provenance.json: parametri, esclusioni e comandi.','']
    (OUT/'report.md').write_text('\n'.join(lines))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(12,4))
    for ax,metric,label in zip(axes,('nonchim_fraction_of_common','f1','bray_curtis'),('Non-chimeric fraction','Exact-reference F1 (provisional)','Bray–Curtis (provisional)')):
        for i,tech in enumerate(TECHS):
            for method,offset,color in [('almaviva',-.12,'#0072B2'),('figaro',.12,'#D55E00')]:
                vals=vector(tech,method,metric)
                ax.scatter(i+offset+np.linspace(-.025,.025,5),vals,color=color,label=method if i==0 else None,s=25)
                ax.plot([i+offset-.06,i+offset+.06],[vals.mean()]*2,color=color,lw=2)
        ax.set_xticks(range(3),TECHS);ax.set_ylabel(label);ax.set_ylim(-.03,1.03)
    axes[0].legend();fig.tight_layout()
    fig.savefig(OUT/'comparison.png',dpi=180);fig.savefig(OUT/'comparison.pdf');plt.close(fig)
    print('\n'.join(lines[:12]))


if __name__=='__main__':main()
