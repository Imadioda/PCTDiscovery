"""Small visual derivatives, reference metrics and checksummed manifest."""
from atlas import save
from aliases import index
from pathlib import Path
import numpy as np,pandas as pd,networkx as nx,json,hashlib,argparse
from sklearn.metrics import precision_recall_fscore_support
from datetime import date
def finalize(w,inputs):
    out=w/'public/data';read=lambda name:json.loads((out/(name+'.json')).read_text())
    graph=read('network');g=nx.Graph();g.add_nodes_from(sorted(graph['nodes']))
    # Only observed topology positions the nodes; prediction-only vertices remain isolates.
    g.add_edges_from((e[0],e[1]) for e in graph['edges'] if e[3]=='extracted')
    graph['positions']={k:v.round(6).tolist() for k,v in nx.spring_layout(g,dim=3,seed=42,iterations=65,method='force').items()};save(out/'network.json',graph)
    p=pd.read_csv(w.parent/'final_test/resultats_test_final/predictions_test.csv')
    labels=sorted(set(p.classe_reelle)|set(p.prediction_finale))
    _,re,f,n=precision_recall_fscore_support(p.classe_reelle,p.prediction_finale,labels=labels,zero_division=0)
    save(out/'class-metrics.json',[[k,int(c),r,v] for k,c,r,v in zip(labels,n,re,f)])
    xyz=np.array(read('umap3')); ids=read('samples')
    xyz-=xyz.mean(axis=0);xyz/=np.abs(xyz).max() # same scale on all dimensions
    ix=np.sort(np.random.default_rng(42).choice(len(xyz),2400,replace=False))
    save(out/'preview.json',[[*xyz[i].round(5),ids[i][1]] for i in ix])
    save(out/'gene-aliases.json',index(read('panel'), inputs/'rag_data.zip'))
    proj=read('projection')
    def sha(p):
        with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
    files={p.relative_to(out).as_posix():sha(p) for p in sorted(out.rglob('*.json')) if p.name!='manifest.json'}
    sources={name:sha(inputs/name) for name in ['xena.gz','rag_data.zip','run_limma.zip','PTCDiscovery_V2_GitHub_Update.zip']}
    save(out/'manifest.json',dict(schema='pct-web/1',exported=date.today().isoformat(),source_commit='a4eea87',samples=len(ids),genes=proj['genes'],cohorts=len(read('cohorts')),panel=len(read('panel')),**read('results-meta'),input_sha256=sources,files=files))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('inputs',type=Path);a=p.parse_args();finalize(Path(__file__).resolve().parents[1],a.inputs)
