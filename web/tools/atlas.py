"""Export real projections and expression summaries from aligned Xena and repo artifacts."""
import argparse, csv, gzip, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits

def save(path, data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,separators=(',',':'))+'\n')
def sid(s): return 'S-'+hashlib.sha256(('pct-atlas-v1:'+s).encode()).hexdigest()[:12]
def run(inputs,repo,out):
    import umap
    from importlib.metadata import version
    meta=pd.read_csv(repo/'models/resultats_binaire/partitions.csv').sort_values('sample')
    assert meta['sample'].is_unique and meta.groupby('patient').partition.nunique().max()==1
    cancers=sorted(meta._primary_disease.unique())
    classes={c:i for i,c in enumerate(cancers)}
    code={'adrenocortical cancer':'ACC','bladder urothelial carcinoma':'BLCA','brain lower grade glioma':'LGG','breast invasive carcinoma':'BRCA','cervical & endocervical cancer':'CESC','cholangiocarcinoma':'CHOL','colon adenocarcinoma':'COAD','diffuse large B-cell lymphoma':'DLBC','esophageal carcinoma':'ESCA','glioblastoma multiforme':'GBM','head & neck squamous cell carcinoma':'HNSC','kidney chromophobe':'KICH','kidney clear cell carcinoma':'KIRC','kidney papillary cell carcinoma':'KIRP','liver hepatocellular carcinoma':'LIHC','lung adenocarcinoma':'LUAD','lung squamous cell carcinoma':'LUSC','mesothelioma':'MESO','ovarian serous cystadenocarcinoma':'OV','pancreatic adenocarcinoma':'PAAD','pheochromocytoma & paraganglioma':'PCPG','prostate adenocarcinoma':'PRAD','rectum adenocarcinoma':'READ','sarcoma':'SARC','skin cutaneous melanoma':'SKCM','stomach adenocarcinoma':'STAD','testicular germ cell tumor':'TGCT','thymoma':'THYM','thyroid carcinoma':'THCA','uterine carcinosarcoma':'UCS','uterine corpus endometrioid carcinoma':'UCEC','uveal melanoma':'UVM'}
    assert set(code)==set(cancers)
    group=meta._primary_disease.map(classes).to_numpy(); normal=(meta.sample_type=='Solid Tissue Normal').to_numpy()
    panel=set('TP53 EGFR KRAS ESR1 ERBB2 BRCA1 BRCA2 MKI67 MYC PTEN PAX8 NKX2-1 COL11A1 SLC6A4 AR'.split())
    with zipfile.ZipFile(inputs/'run_limma.zip') as z:
        genes=None
        for n in sorted(n for n in z.namelist() if n.endswith('/resultats_complets.csv')):
            d=pd.read_csv(z.open(n)); g=set(d.gene);assert genes is None or genes==g
            genes=g
            for sign in (-1,1):
                panel.update(d.loc[(d.effect_log2_scale*sign>0)&(d.fdr_bh_treat<=.05)].assign(magnitude=lambda t: t.effect_log2_scale.abs()).nlargest(5,'magnitude').gene)
    panel &= genes; seen=set(); seq=0; data=np.empty((len(genes),len(meta)),dtype='float32'); names=[]
    with gzip.open(inputs/'xena.gz','rt') as f:
        header=f.readline().rstrip('\r\n').split('\t')[1:]
        # Mirror pandas.read_csv in DataMerge: the unsuffixed sample maps to the first occurrence.
        first={}
        for i,k in enumerate(header):first.setdefault(k,i)
        idx=np.array([first[s] for s in meta['sample']])
        for line in f:
            gene,vals=line.rstrip('\n').split('\t',1)
            if gene=='SLC35E2':seq+=1;gene+='_'+str(seq)
            if gene not in genes:continue
            if gene in seen: raise ValueError(f'Duplicate gene {gene}')
            seen.add(gene); row=np.fromstring(vals,sep='\t',dtype='float32')
            if len(row)!=len(header) or not np.isfinite(row[idx]).all():raise ValueError(gene)
            data[len(names)]=row[idx];names.append(gene)
    assert seen==genes
    print('Aligned',data.shape,flush=True)
    # Chunked variance to avoid a second full-size matrix.
    var=np.concatenate([a.var(axis=1,dtype=np.float64) for a in np.array_split(data,100)])
    best=np.lexsort((np.array(names),-var))[:1000]
    x=data[best].T.copy(); pca=PCA(n_components=40,svd_solver='randomized',random_state=42)
    with threadpool_limits(limits=2): pcs=pca.fit_transform(x)
    palette=['#efaa6a','#5addcd','#af9aff','#ef81b2','#75baff','#e9d76d','#6dd09e','#fc987b','#aba6ee','#69cce5','#f1b6d2','#b4d873','#cf98f5','#fdc58b','#82d5cf','#7e9ef3','#d893c0','#a4cc87','#b9acff','#77d1ad','#f4ac94','#67bed8','#f4cf67','#baa0de','#7dc0a6','#ec92ae','#b5bfea','#c2d975','#68d4de','#e8a4db','#f5b879','#93b3df']
    groups=[dict(name=c,code=code[c],color=palette[i],n=int((group==i).sum()),normal=int(((group==i)&normal).sum())) for i,c in enumerate(cancers)]
    samples=[[sid(s),int(g),int(n)] for s,g,n in zip(meta['sample'],group,normal,strict=True)]
    assert len(set(s[0] for s in samples))==len(samples)
    save(out/'samples.json',samples)
    save(out/'cohorts.json',groups)
    save(out/'pca.json',pcs[:,:3].round(5).astype(float).round(5).tolist())
    for i,name in enumerate(names):
        if name not in panel:continue
        rows=[]
        for j in range(len(groups)):
            for status in (0,1):
                values=data[i,(group==j)&(normal==status)]
                if len(values):
                    rows.append([j,status,len(values),*np.round(np.quantile(values,[0,.25,.5,.75,1]),5).tolist()])
        save(out/'expression'/f'{name}.json',rows)
    save(out/'panel.json',sorted(panel))
    save(out/'projection.json',dict(n=len(meta),genes=len(names),features=[names[i] for i in best],pca_variance=pca.explained_variance_ratio_.tolist(),seed=42,versions={m:version(m) for m in ['numpy','scikit-learn','umap-learn','pandas','numba','llvmlite','scipy','pynndescent']},xena_sha256=hashlib.file_digest(open(inputs/'xena.gz','rb'),'sha256').hexdigest()))
    for k in (3,2):
        proj=umap.UMAP(n_components=k,n_neighbors=15,min_dist=.15,metric='euclidean',random_state=42,n_jobs=1,n_epochs=200).fit_transform(pcs)
        assert np.isfinite(proj).all()
        save(out/f'umap{k}.json',proj.astype(float).round(5).tolist())
        print('UMAP',k,'done',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('inputs',type=Path);p.add_argument('--repo',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[1]/'public/data')
    a=p.parse_args();run(a.inputs,a.repo,a.out)
