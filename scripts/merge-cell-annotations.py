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

annotations = pd.read_csv(snakemake.input.annotations, sep='\t')
annotations['cellbc'] = annotations['batch'] + '_' + annotations['bc']
del annotations['batch']
del annotations['bc']
annotations = annotations.set_index('cellbc')
# Remove trailing numbers from each annotation
annotations['celltype'] = annotations['celltype'].str.replace('[1-4]$','', regex=True)


# 'Astro', 'Endo', 'Epend', 'Gad', 'Glut', 'Micro', 'Olig', 'Opc'


def merge_celltypes(h5_path, annotations_df, libraryid):
    celltypes = list(annotations_df['celltype'].unique())
    adata = sc.read_h5ad(h5_path)
    adata.var_names_make_unique()
    adata.obs['cellbc'] = libraryid + '_' + adata.obs_names
    adata.obs_names = adata.obs['cellbc'].astype(str)
    del adata.obs['cellbc']
    adata.obs = adata.obs.join(annotations_df, how="left")
    # Exclude unannotated cells
    adata = adata[adata.obs['celltype'].notna()].copy()
    # For every celltype, write library's celltype h5ad
    out_dir = Path(h5_path).parent / libraryid
    out_dir.mkdir(parents=True, exist_ok=True)
    for celltype in celltypes:
        out_name = Path(h5_path).parent.as_posix() + '/' + libraryid + '/' + celltype + '.h5ad'
        h5_sub = adata[adata.obs['celltype'] == celltype].copy()
        h5_sub.write_h5ad(out_name)


merge_celltypes(snakemake.input.h5_in, annotations, snakemake.wildcards.library)






