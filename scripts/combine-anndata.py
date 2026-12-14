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

demux = pd.read_csv(snakemake.input.donor_mapping, sep='\t')
demux = demux.rename(columns={'SUBLIB': 'sublibrary', 'LIB':'batch', 'REGION':'region'})
demux = demux.set_index('sublibrary')


adata = ad.concat([sc.read_h5ad(x) for x in snakemake.input.h5_list])
adata.obs['batch'] = adata.obs['sublibrary'].str.split('.').str[0]


# Merge in table of demultiplexed IDs
adata.obs = (
    adata.obs.reset_index()
    .merge(demux, on="sublibrary", how="left")
    .set_index("cellbc")  # Replace "index" with adata.obs.index.name if it has one
)

# Exclude NAs (cells without assigned individualID)
adata = adata[adata.obs['IndividualID'].notna()].copy()


adata.write_h5ad(snakemake.output.merged_h5)
