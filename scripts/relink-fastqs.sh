#!/usr/bin/env bash

READS_DIR=$(readlink -e ${snakemake_params[reads_raw]})
READS_ORGANIZED=$(readlink -m ${snakemake_params[reads_organized]})

for file in $READS_DIR/*.fastq.gz; do
    bn=$(basename $file)
    library=$(echo $bn | cut -d '-' -f 1)
    newbn=$(echo $bn | sed -E 's/^.+-GEX_S[0-9]{1,2}//g')
    newdir="${READS_ORGANIZED}/${library}"
    mkdir -p ${newdir}
    ln -s $file "${newdir}/sample_S1${newbn}"
done

touch ${snakemake_output[donefile]}