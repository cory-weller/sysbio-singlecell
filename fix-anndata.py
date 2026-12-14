#!/usr/bin/env python3


import sys
import anndata as ad
import pandas as pd
import numpy as np
import scanpy as sc
import scipy
# import pyarrow
from pathlib import Path

h5_in = 'DATA/merged.h5ad'

# adata = ad.read_h5ad(h5_in, backed="r")
# obs = adata.obs.copy()
# adata.file.close()

adata = sc.read_h5ad('DATA/merged.h5ad')

adata.obs['sample_id'] = adata.obs['IndividualID'].astype(str) + '_' + adata.obs['region'].astype(str)
del adata.obs['region']
adata.obs = adata.obs.rename(columns={'IndividualID':'participant_id','celltype':'cell_type'})
del adata.obs['n_genes_by_counts']
del adata.obs['total_counts']
del adata.obs['total_counts_rb']
del adata.obs['pct_counts_rb']
del adata.obs['total_counts_mt']
del adata.obs['pct_counts_mt']
del adata.obs['doublet_score']
del adata.obs['sublibrary']
adata.obs['libraryBatch___barcode'] = adata.obs.index.astype(str).str.replace('-1$','', regex=True).str.replace('_','___')
adata.obs_names = adata.obs['libraryBatch___barcode'].astype(str)
adata.obs
del adata.obs['libraryBatch___barcode']

adata.obs['cohort'] = 'AD_DiverseCohorts'
del adata.obs['batch_x']
del adata.obs['batch_y']

adata.obs = adata.obs[['cohort','participant_id','sample_id','cell_type']]
# change cell type labels here


mapping = {
'Glut' : 'ExNeu',
'Gad' : 'InNeu',
'Opc' : 'Opc',
'Olig' : 'Olig',
'Astro' : 'Astro',
'Epend' : 'Epend',
'Micro' : 'Micro',
'Endo' : 'Endo',
}
#rev_lookup = dict(zip(samplekey['batch_id'], samplekey['batchid']))

adata.obs['cell_type'] = adata.obs['cell_type'].map(mapping)


adata.write_h5ad('DATA/AD_DiverseCohorts-merged.h5ad')
