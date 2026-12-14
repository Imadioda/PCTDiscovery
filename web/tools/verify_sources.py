"""Numerical checks against the source files, independent of the UI exporter."""
import argparse, csv, gzip, hashlib, json, zipfile
from pathlib import Path
import numpy as np,pandas as pd
def verify(inputs,w):
    out=w/'public/data';read=lambda s:json.loads((out/(s+'.json')).read_text())
    p=pd.read_csv(w.parent/'models/resultats_binaire/partitions.csv')
    assert p.groupby('patient').partition.nunique().max()==1
    # Compare ALL reported numbers for each contrast, not only the selected genes.
    with zipfile.ZipFile(inputs/'run_limma.zip') as z:
        for c in read('contrasts'):
            path=next(n for n in z.namelist() if n.endswith('/'+c['id']+'/resultats_complets.csv'))
            src=pd.read_csv(z.open(path)).set_index('gene')
            d=pd.DataFrame(read('de/'+c['id']),columns=['gene','effect_log2_scale','p_value_treat','fdr_bh_treat']).set_index('gene')
            pd.testing.assert_frame_equal(src[d.columns].sort_index(),d.sort_index(),check_exact=True)
    # Independent reading of selected marker rows at full original precision.
    ref={'TP53','EGFR','ESR1'}; cohorts=read('cohorts')
    with gzip.open(inputs/'xena.gz','rt') as f:
        header=next(csv.reader([f.readline().rstrip('\n')],delimiter='\t'))[1:]
        indices={s:header.index(s) for s in p['sample']} # first occurrence
        for line in f:
            gene,_,rest=line.partition('\t')
            if gene not in ref:continue
            values=np.array(rest.strip().split('\t'),dtype=float)
            for i,normal,n,*q in read('expression/'+gene):
                samples=p.loc[(p._primary_disease==cohorts[i]['name'])&(p.sample_type==('Solid Tissue Normal' if normal else 'Primary Tumor')),'sample']
                v=values[[indices[k] for k in samples]]; assert n==len(v)
                np.testing.assert_allclose(q,np.quantile(v,[0,.25,.5,.75,1]),atol=6e-6,rtol=0)
            ref.remove(gene)
            if not ref:break
    assert not ref
    # All saved scores, all class labels, pseudonymous joins, including false calls.
    demo={r[0]:r for r in read('predictions')}
    for r in pd.read_csv(w.parent/'final_test/resultats_test_final/predictions_test.csv').itertuples():
        k='S-'+hashlib.sha256(('pct-atlas-v1:'+r.sample).encode()).hexdigest()[:12]
        v=demo[k];assert v[1:4]==[r.classe_reelle,r.prediction_finale,r.score_tumoral]
        if r.prediction_tissu=='Tumoral':
            assert v[4]==[[getattr(r,'cancer_'+str(i)),getattr(r,'score_cancer_'+str(i))] for i in [1,2,3]]
    print('PASS: patient disjointness; all DE rows and 2,089 saved predictions; independent Xena quantiles for three marker genes across all tissue/cohort groups.')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('inputs',type=Path);verify(a.parse_args().inputs,Path(__file__).resolve().parents[1])
