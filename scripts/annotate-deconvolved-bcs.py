#!/usr/bin/env python3

import anndata as ad
import pandas as pd
import scanpy as sc
import scipy
#from pathlib import Path

with open(snakemake.input.bc0, 'r') as infile:
    bc_0 = infile.read().strip().split()

with open(snakemake.input.bc1, 'r') as infile:
    bc_1 = infile.read().strip().split()

with open(snakemake.input.bc2, 'r') as infile:
    bc_2 = infile.read().strip().split()

adata = sc.read_10x_h5(snakemake.input.cbh5)

adata.obs["sublibrary"] = "unassigned"

# Assign "0" to matching cells
adata.obs["sublibrary"] = adata.obs["sublibrary"].astype(str)
adata.obs.loc[adata.obs_names.isin(bc_0), "sublibrary"] = snakemake.wildcards.library + '.0'
adata.obs.loc[adata.obs_names.isin(bc_1), "sublibrary"] = snakemake.wildcards.library + '.1'
adata.obs.loc[adata.obs_names.isin(bc_2), "sublibrary"] = snakemake.wildcards.library + '.2'

# convert to categorical (recommended before writing h5ad)
adata.obs["sublibrary"] = adata.obs["sublibrary"].astype("category")

adata.write_h5ad(snakemake.output.annotated)



