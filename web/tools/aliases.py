"""Index only identifiers resolvable to our expression panel; retain ambiguity."""
import zipfile
import pandas as pd
def index(panel,archive):
    with zipfile.ZipFile(archive) as z:
        h=pd.read_csv(z.open('rag_data/references/hgnc_complete_set.txt'),sep='\t',dtype=str,usecols=['symbol','status','alias_symbol','prev_symbol','hgnc_id','ensembl_gene_id','entrez_id']).fillna('')
    resolved={};panel=set(panel)
    for r in h[h.status=='Approved'].itertuples():
        for key in [r.symbol,r.hgnc_id,r.ensembl_gene_id,'NCBIGene:'+r.entrez_id if r.entrez_id else '',*r.alias_symbol.split('|'),*r.prev_symbol.split('|')]:
            if key:resolved.setdefault(key.upper(),set()).add(r.symbol)
    return {k:sorted(v) for k,v in sorted(resolved.items()) if v & panel}
