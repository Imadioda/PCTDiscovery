"""Publish allowlisted fields only. Inputs are never copied into the web root."""
import argparse,zipfile,json,hashlib
from pathlib import Path
import pandas as pd
from sklearn.metrics import accuracy_score,balanced_accuracy_score,roc_auc_score,confusion_matrix,f1_score
from atlas import save,sid
def read(z,s):
    matches=[n for n in z.namelist() if n.endswith('/'+s) and not n.startswith('__MACOSX')]
    assert len(matches)==1,s
    return z.open(matches[0])
def run(inputs,repo,out):
    summary=pd.read_csv(repo/'differential_expression/synthese_analyses.csv')
    plan=pd.read_csv(repo/'differential_expression/plan_analyses.csv').set_index('comparison_id')
    contrasts=[]
    with zipfile.ZipFile(inputs/'run_limma.zip') as z:
        for r in summary.itertuples():
            key=r.comparison_id
            df=pd.read_csv(read(z,key+'/resultats_complets.csv'))
            assert len(df)==r.n_genes_tested and df.gene.is_unique and set(df.comparison_id)=={key}
            keep=df.fdr_bh_treat<=.05
            assert ((df.effect_log2_scale>=1)&keep).sum()==r.n_up and ((df.effect_log2_scale<=-1)&keep).sum()==r.n_down
            save(out/'de'/(key+'.json'),df[['gene','effect_log2_scale','p_value_treat','fdr_bh_treat']].values.tolist())
            contrasts.append(dict(id=key,name=plan.loc[key,'disease'],normal=r.n_normal,tumor=r.n_tumor,pairs=r.n_paired_patients,up=r.n_up,down=r.n_down,n=len(df)))
    save(out/'contrasts.json',contrasts)
    p=pd.read_csv(repo/'final_test/resultats_test_final/predictions_test.csv')
    m=pd.read_csv(repo/'models/resultats_binaire/partitions.csv')
    assert set(p['sample'])==set(m.loc[m.partition=='test','sample']) and p['sample'].is_unique
    y=p.classe_reelle!='Normal'; yhat=p.prediction_tissu=='Tumoral'
    metrics=dict(n=len(p),auc=roc_auc_score(y,p.score_tumoral),balanced=balanced_accuracy_score(y,yhat),accuracy=accuracy_score(y,yhat),chain=accuracy_score(p.classe_reelle,p.prediction_finale),macro=f1_score(p.classe_reelle,p.prediction_finale,average='macro'),cm=confusion_matrix(y,yhat,labels=[False,True]).tolist(),splits=m.partition.value_counts().to_dict())
    save(out/'models.json',metrics)
    save(out/'predictions.json',[[sid(r.sample),r.classe_reelle,r.prediction_finale,r.score_tumoral,[[getattr(r,'cancer_'+str(i)),getattr(r,'score_cancer_'+str(i))] for i in (1,2,3)] if r.prediction_tissu=='Tumoral' else []] for r in p.itertuples()])
    with zipfile.ZipFile(inputs/'PTCDiscovery_V2_GitHub_Update.zip') as z:
        def bundle(name):return json.load(read(z,'retrieval_bundle/'+name+'.json'))
        nodes={n['id']:[(n['labels'] or [n['id']])[0],n['type']] for n in bundle('entities')}
        edges=[]
        for e in bundle('observed_relations'):
            if e['status']!='automatically_extracted':continue
            pubs=sorted({v['publication_id'].split(':')[-1] for v in e['source_evidence'] if v.get('publication_id')})
            edges.append([e['subject'],e['object'],e['predicate'].split(':')[-1],'extracted',pubs,e['retrieval_comparisons'],None,e['quality_flags'],e['directed']])
        for e in bundle('predicted_relations'):
            edges.append([e['subject'],e['object'],e['relation'][1].split(':')[-1],'predicted',[],[],e['score_logit'],[],False])
        ids={v for edge in edges for v in edge[:2]}
        save(out/'network.json',dict(nodes={i:nodes[i] for i in sorted(ids)},edges=edges))
        save(out/'gnn.json',json.load(read(z,'validation/enriched/aggregate_metrics.json')))
    with zipfile.ZipFile(inputs/'rag_data.zip') as z:
        links=pd.read_csv(read(z,'literature_all_cancers/gene_article_links.csv'))
        articles=json.load(read(z,'literature_all_cancers/articles.json'))
        refs=[]
        excludes=json.loads((repo/'knowledge_graph/ptc_kg/exclusions.json').read_text())['excluded_links']
        for a in articles:
            if a['publication_flags'] or not str(a.get('pmid') or '').isdigit():continue
            matches=[[r.comparison_id,r.approved_symbol] for r in links[links.article_id==a['article_id']].itertuples() if not any(all(getattr(r,k)==d[k] for k in ('article_id','approved_symbol','comparison_id')) for d in excludes)]
            if matches: refs.append([a['pmid'],a['title'],a['year'],matches])
        save(out/'references.json',refs)
    save(out/'results-meta.json',dict(contrasts=len(contrasts),de_rows=sum(c['n'] for c in contrasts),refs=len(refs),network_nodes=len(ids),extracted=sum(e[3]=='extracted' for e in edges),predicted=sum(e[3]=='predicted' for e in edges)))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('inputs',type=Path);a=p.parse_args()
    w=Path(__file__).resolve().parents[1];run(a.inputs,w.parent,w/'public/data')
