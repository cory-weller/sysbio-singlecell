#!/usr/bin/env Rscript

filenames <- list.files('DATA', recursive=TRUE, pattern='*.rda$', full.names=TRUE)

library(foreach)
library(data.table)

# for(filename in filenames) {
#     celltype <- strsplit(basename(filename), '[_\\.]')[[1]][3]
#     load(filename)
#     rm(gex_mat)
#     gc()
#     setDT(meta_mat)
#     meta_mat[, 'celltype' := celltype]
#     subset <- meta_mat[, .SD, .SDcols=c('batch','bc','celltype')]
#     fwrite(subset, file=paste0(dirname(filename), '/', celltype, '.tsv'), sep='\t', quote=F, row.names=F, col.names=T)
#     rm(meta_mat)
#     gc()
# }


celltypes <- foreach(filename = filenames, .combine='rbind') %do% {
    celltype <- strsplit(basename(filename), '[_\\.]')[[1]][3]
    load(filename)
    rm(gex_mat)
    gc()
    setDT(meta_mat)
    meta_mat[, 'celltype' := celltype]
    subset <- meta_mat[, .SD, .SDcols=c('batch','bc','celltype')]
    rm(meta_mat)
    gc()
    return(subset[])
}


fwrite(celltypes, file=snakemake@output[['annotations']], quote=F, row.names=F, col.names=T, sep='\t')

