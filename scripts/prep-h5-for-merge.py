#!/usr/bin/env python3

import anndata as ad
import pandas as pd
import scanpy as sc
import scipy
from pathlib import Path
import numba
import os

n = min(snakemake.threads, numba.config.NUMBA_NUM_THREADS, len(os.sched_getaffinity(0)))
sc.settings.n_jobs = n
numba.set_num_threads(n)



adata = sc.read_h5ad(snakemake.input.h5_in)
adata.var_names_make_unique()


adata.layers['counts'] = adata.X.copy()
#adata.raw = adata

# Add mitochondrial and ribosomal markers
adata.var['mt'] = adata.var_names.str.startswith('MT-')
adata.var['rb'] = adata.var_names.str.startswith(('RPL', 'RPS'))

# Calculate QC metrics
sc.pp.calculate_qc_metrics(adata, qc_vars=['rb', 'mt'], percent_top=None, log1p=False, inplace=True)

# Normalize data as CPM
sc.pp.normalize_total(adata)
adata.layers['cpm']=adata.X.copy()

# Logarithmize the data
sc.pp.log1p(adata)
adata.layers['log-norm']=adata.X.copy() 


# Threshold below a given mitochondria percent
adata = adata[adata.obs['pct_counts_mt'] < snakemake.params.mito_max].copy()

# Threshold above a given genes per cell threshold
adata = adata[adata.obs['n_genes_by_counts'] > snakemake.params.genes_min].copy()

# Threshold below a given ribosome threshold
adata = adata[adata.obs['pct_counts_rb'] < snakemake.params.ribo_max].copy()

# Recompute doublet score based on filtered data
sc.pp.scrublet(adata, expected_doublet_rate=(adata.n_obs / 1000) * 0.008, threshold=snakemake.params.doublet_max, n_prin_comps=10)

# Remove doublets
adata = adata[adata.obs['predicted_doublet'] == False].copy()

# Remove unassignedcells
adata = adata[adata.obs['sublibrary'] != 'unassigned'].copy()

del adata.obs['predicted_doublet']

del adata.layers["cpm"]
del adata.layers["log-norm"]

adata.write_h5ad(snakemake.output.h5_out)
