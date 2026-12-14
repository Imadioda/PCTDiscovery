# Data contracts · pct-web/1
All JSON is local, below public/data, fetched as needed. Tuple positions are documented below. No row order may change in a single projection without regenerating the aligned files.
| File | Record |
|---|---|
| manifest | scope, counts, source revision, hashes of input archives and output data files (excludes itself) |
| samples, cohorts | [display ID, zero-based cohort index, isNormal (0/1)]; cohort rows give code, disease, color and counts |
| umap2, umap3, pca | numeric coordinate arrays in sample order; PCA contains PC1–3. Independent UMAP fits, not two slices of the same fit |
| projection, preview | exact features and explained variance fractions, parameters/versions; deterministic 2,400-point overview subset centered and scaled isotropically from UMAP3 |
| panel, gene-aliases, expression/SYMBOL | targeted panel, candidate mappings for HGNC/Ensembl/NCBIGene identifiers and aliases; [cohort, isNormal, n, min, Q1, median, Q3, max]. Labels with multiple mappings require a choice |
| contrasts, de/CONTRAST | metadata including paired patients; [original gene label, estimated tumor-minus-normal effect, raw TREAT p, BH-adjusted TREAT p]. FDR=0 capped only when plotting negative log, never in exported results |
| models, class-metrics, predictions | internal test metrics and split sizes; [class,n,recall,F1]; [display ID, known label, final prediction, binary score, list of [class, score] for routed samples] |
| network | nodes keyed by source identifier: [label,type]; positions: [x,y,z]; edges: [subject,object,predicate,status,PMIDs,retrieval cohorts,GNN logit or null,quality flags,directed]. Extracted edges retain source semantics; model scores and source PMIDs are mutually exclusive |
| references | [PMID,title,year,list of [retrieval contrast,gene]]. Metadata-only search, not evidence that the paper validates its retrieval query |
| gnn | reference experiment metrics for each architecture; same split across initializations |
