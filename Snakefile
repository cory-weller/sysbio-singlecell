#!/usr/bin/env python3
import sys
from pathlib import Path
sys.tracebacklimit = 0

configfile: 'config.yaml'

from sc_workflows.scripts.helpers import DotDict
config = DotDict(config)

with open(config.sample_list, 'r') as infile:
    libraries = [x.strip() for x in infile.readlines()]

libraries.remove('VR297')   # Not enough cells

library_csv_files = expand(config.cellranger.dir +'/{library}/libraries.csv', library=libraries)
cellranger_files = expand(config.cellranger.dir +'/{library}/possorted_genome_bam.bam', library=libraries)
cellbender_files = expand(config.cellbender.dir +'/{library}/output_filtered.h5', library=libraries)
qc_bc_files = expand(config.cellbender.dir +'/{library}/qc-barcodes.txt', library=libraries)
qc_bam_files = expand(config.cellranger.dir +'_QC/{library}/possorted_genome_bam.bam', library=libraries)
pileup_files = expand(config.data_dir +'/FREEMUXLET/{library}/ALL_AF_qc_bam.vcf.gz', library=libraries)
cellsnp_files = expand(config.cellranger.dir +'_QC/{library}/cellSNP/cellSNP.cells.sorted.vcf.gz', library=libraries)
# vireo_files = expand(config.vireo.dir +'/{library}/chunk_{CHUNK}/donor_ids.tsv', library=libraries, CHUNK=range(10))
# vireo_single_files = expand(config.vireo.dir +'/{library}/vireo/donor_ids.tsv', library=libraries)
# demux_h5 = expand(config.cellbender.dir + '/{library}/demux.h5', library=libraries)
annotated_h5s=expand(config.data_dir + '/DECONVOLVED/{library}.h5ad', library=libraries)
merge_ready_h5=expand(config.data_dir + '/MERGE-READY/{library}.h5ad', library=libraries)
annotations = config.data_dir + '/AMP-cell-annotations.tsv'
annotated_h5s = expand(config.data_dir + '/MERGE-READY/{library}/{celltype}.h5ad', library=libraries, celltype=config.celltypes)
merged_h5 = config.data_dir + '/merged.h5ad'

relink_checkfile = config.preprocess.reads_organized + '/.relink.done'

to_run = cellsnp_files
print("TARGETS:", to_run)
rule all:
    input: to_run

localrules: get_synapse_metadata, relink_fastqs, download_synapse_data, rename_files, build_library_csv, download_10x_subset_binary, merge_cell_annotations, download_variants

print("TARGETS:", rules.all.input)

##############################
# MODULE IMPORTS
##############################
module sc_workflows:
    snakefile: 'sc_workflows/Snakefile'
    config: config


# 1. download manifest of synapse objects
use rule get_synapse_metadata from sc_workflows

# 2. iterate over manifest and download files
use rule download_synapse_data from sc_workflows

# 3. create symlinked directory of FASTQs such that cellranger can accept as inputs
rule relink_fastqs:
    '''
    Relinks fastqs into new directory structure for ease of library.csv definition
    '''
    input: config.synapse.metadata_file
    output: donefile=config.preprocess.reads_organized + '/.relink.done'
    params:
        reads_raw=config.preprocess.reads_raw,
        reads_organized=config.preprocess.reads_organized
    script: 'scripts/relink-fastqs.sh'

# 4. create csv files that define each cellranger run
rule build_library_csv:
    output: config.cellranger.dir + '/{library}/libraries.csv'
    shell:
        '''
        dir_relative='DATA/READS_LINKED/{wildcards.library}'
        dir_abs=$(readlink -m $dir_relative)
        mkdir -p $dir_abs
        echo "fastqs,sample,library_type," > {output}
        echo "$dir_abs,sample,Gene Expression," >> {output}
        '''

# 5. run cellranger
use rule run_cellranger from sc_workflows with:
    params: chemistry = 'ARC-v1'

# 6. run cellbender
use rule cellbender_apptainer from sc_workflows

# 7. get list of barcodes that pass QC filters
use rule qc_barcodes from sc_workflows

# 8. download the 10x subset binary, if not already present
use rule download_10x_subset_binary from sc_workflows

# 9. extract only the reads from cells that pass QC filters
use rule extract_qc_barcodes from sc_workflows

# 10. Create pileup in preparation for running cellsnplite
use rule pileup_qc_bam from sc_workflows

# 11. Download the cellsnplite variants file, if not already present
use rule download_variants from sc_workflows

# 12. Run cellsnplite
use rule cellsnplite from sc_workflows

# 13. Annotate each cell with its deconcolved donor ID
rule build_subset_hdf5:
    '''
    Given a SUBlibrary plus its individalID and region,
    import cellbender h5 and its sublibrary lists, i.e. DATA/FREEMUXLET/{libraryID}/{0,1,2}.singlets
    then annotate the 'sublibrary' column as {library.sublibrary}
    unknown cells retained as 'unassigned'
    '''
    input: 
            cbh5=config.cellbender.dir + '/{library}/output_filtered.h5',
            bc0=config.data_dir + '/FREEMUXLET/{library}/0.singlets',
            bc1=config.data_dir + '/FREEMUXLET/{library}/1.singlets',
            bc2=config.data_dir + '/FREEMUXLET/{library}/2.singlets',
    output: annotated=temp(config.data_dir + '/DECONVOLVED/{library}.h5ad')
    resources:
        mem_mb = config.qc.mem_mb,
        slurm_partition='quick'
    conda: 'sc_workflows/envs/python-env.yaml'
    script: 'scripts/annotate-deconvolved-bcs.py'

# 14. QC filtering
rule prep_h5_merging:
    '''
    modify cell barcode to {library-barcode}
    make features unique
    filter based on qc thresholds
    '''
    input: h5_in=config.data_dir + '/DECONVOLVED/{library}.h5ad'
    output: h5_out=temp(config.data_dir + '/MERGE-READY/{library}.h5ad')
    resources:
        mem_mb = config.qc.mem_mb,
        slurm_partition='quick'
    container: config.apptainer.python
    threads: 1
    params:
        genes_min = config.qc.genes_min,
        mito_max = config.qc.mito_max,
        ribo_max = config.qc.ribo_max,
        doublet_max = config.qc.doublet_max
    script: 'scripts/prep-h5-for-merge.py'

# 15. Import R data files and outputs their cell type annotations
rule get_cell_annotations:
    '''
    Loads 'rda' objects in R and exports a single tsv for all celltype annotations
    '''
    output: annotations=config.data_dir + '/AMP-cell-annotations.tsv'
    resources:
        mem_mb = config.qc.mem_mb,
        slurm_partition='quick'
    container: config.apptainer.r
    threads: 1
    script: 'scripts/get-cell-annotations.R'

# 16. Merges cell type annotations with each individual h5 object
rule merge_cell_annotations:
    '''
    Loads 'rda' objects in R and exports a single tsv for all celltype annotations
    '''
    input: annotations=config.data_dir + '/AMP-cell-annotations.tsv',
           h5_in=config.data_dir + '/MERGE-READY/{library}.h5ad'
    output: expand(config.data_dir + '/MERGE-READY/{{library}}/{celltype}.h5ad', celltype=config.celltypes)
    resources:
        mem_mb = config.qc.mem_mb,
        slurm_partition='quick'
    container: config.apptainer.python
    threads: 1
    script: 'scripts/merge-cell-annotations.py'

# 17. Combines all h5 objects into a single large object
rule combine_anndata:
    '''
    Combines all anndata objects into one large object
    '''
    input: h5_list=expand(config.data_dir + '/MERGE-READY/{library}/{celltype}.h5ad', library=libraries, celltype=config.celltypes),
           donor_mapping=config.data_dir + '/FREEMUXLET/FINGERPRINTS/deconcolved.tsv'
    output: merged_h5 = config.data_dir + '/merged.h5ad'
    resources:
        mem_mb = config.merge.mem_mb,
        slurm_partition=config.merge.partition,
        runtime=config.merge.runtime,
        cpus_per_task=config.merge.cpus_per_task
    container: config.apptainer.python
    threads: 1
    script: 'scripts/combine-anndata.py'



# fix_donor_list rule?



# rule intersect_qc_bam:
#     '''
#     Generates filtered (for reduced memory usage) bam file needed for popscle dsc-pileup
#     ~60 mins with 1 cpu
#     '''
#     input:
#         cellranger_bam=f"{data_dir}/CELLRANGER/{{libraryID}}/qc_bam.bam",
#         vcf=f"{data_dir}/FREEMUXLET/{{libraryID}}/ALL_AF_qc_bam.vcf.gz"
#     output:
#         intersect_bam=f"{data_dir}/FREEMUXLET/{{libraryID}}/AF_qc_bam.filtered.bam"
#     envmodules:
#         'bedtools/2.31.1'
#     shell:
#         '''
#         bedtools intersect \
#             -a {input.cellranger_bam} \
#             -b {input.vcf} \
#             -u > {output.intersect_bam}
#         '''


# rule dsc_pileup_qc_bam:
#     '''
#     Generates files required for freemuxlet
#     '''
#     input:
#         bam=f"{data_dir}/FREEMUXLET/{{libraryID}}/AF_qc_bam.filtered.bam",
#         vcf=f"{data_dir}/FREEMUXLET/{{libraryID}}/ALL_AF_qc_bam.vcf.gz"
#     output:
#         f"{data_dir}/FREEMUXLET/{{libraryID}}/allsites_pileup_qc_bam.plp.gz"
#     envmodules:
#         'popscle/0.1_20210927'
#     params:
#         workdir=f"{data_dir}/FREEMUXLET/{{libraryID}}"
#     shell:
#         '''
#         cd {params.workdir}
        
#         popscle dsc-pileup \
#             --sam {input.bam} \
#             --vcf {input.vcf} \
#             --out allsites_pileup_qc_bam
#         '''


# rule freemuxlet_qc_bam:
#     '''
#     Generates predicted donor groups in multiplexed 10X sequencing run
#     '''
#     input:
#         bam=f"{data_dir}/FREEMUXLET/{{libraryID}}/allsites_pileup_qc_bam.plp.gz",
#     output:
#         clusters=f"{data_dir}/FREEMUXLET/{{libraryID}}/qc_bam_demux.clust1.samples.gz",
#         cl0=f"{data_dir}/FREEMUXLET/{{libraryID}}/0-qc_bam.singlets",
#         cl1=f"{data_dir}/FREEMUXLET/{{libraryID}}/1-qc_bam.singlets",
#         cl2=f"{data_dir}/FREEMUXLET/{{libraryID}}/2-qc_bam.singlets"
#     envmodules:
#         'popscle/0.1_20210927',
#     params:
#         workdir= f"{data_dir}/FREEMUXLET/{{libraryID}}",
#         nsamples=3,
#         min_umi=500,
#         min_reads=100
#     shell:
#         '''
#         cd {params.workdir}
#         popscle freemuxlet \
#             --plp allsites_pileup_qc_bam \
#             --min-umi {params.min_umi} \
#             --nsample {params.nsamples} \
#             --out qc_bam_demux
        
#         zcat {output.clusters} | awk '$2 != "." && $4 >= {params.min_reads} && $5 == "SNG" {{f=$13"-qc_bam.singlets"; print $2 > f}}'
#         '''


# rule crosscheck_fingerprints:
#     '''
#     '''
#     envmodules:
#         'GATK/4.6.2.0',
#         'bcftools/1.23'
#     input:
#         S1 = data_dir + "/FREEMUXLET/{LIB1}/qc_bam_demux.clust1.vcf.gz",
#         S2 = data_dir + "/FREEMUXLET/{LIB2}/qc_bam_demux.clust1.vcf.gz"
#     output:
#         data_dir + "/FREEMUXLET/FINGERPRINTS/{LIB1}_{LIB2}.fingerprints.txt"
#     params:
#         HAPMAP = f"{data_dir}/hg38_chr.reorder.map",
#         PAR_SLURM_ID=os.environ['SLURM_JOB_ID'],
#     shell:
#         '''
#         if [ -z ${{SLURM_JOB_ID:-}} ]; then export SLURM_JOB_ID={params.PAR_SLURM_ID}; fi; export TMPDIR=/lscratch/$SLURM_JOB_ID
#         cd $TMPDIR

#         # freemuxlet outputs a malformed vcf where ref and alt alleles are identical. Correct this with bcftools:
#         bcftools view -v snps,indels {input.S1} > {wildcards.LIB1}.vcf
#         bcftools view -v snps,indels {input.S2} > {wildcards.LIB2}.vcf

#         # Rename library 1 vcf so sample names include library and cluster 0,1,2
#         echo "CLUST0 {wildcards.LIB1}.0" > rename1.txt
#         echo "CLUST1 {wildcards.LIB1}.1" >> rename1.txt
#         echo "CLUST2 {wildcards.LIB1}.2" >> rename1.txt
#         bcftools reheader -s rename1.txt -o {wildcards.LIB1}.renamed.vcf {wildcards.LIB1}.vcf

#         # Rename library 2 vcf so sample names include library and cluster 0,1,2
#         echo "CLUST0 {wildcards.LIB2}.0" > rename2.txt
#         echo "CLUST1 {wildcards.LIB2}.1" >> rename2.txt
#         echo "CLUST2 {wildcards.LIB2}.2" >> rename2.txt
#         bcftools reheader -s rename2.txt -o {wildcards.LIB2}.renamed.vcf {wildcards.LIB2}.vcf
        
#         # Allow exit code of 1 to continue
#         set +e
        
#         # Run fingerprint check
#         gatk CrosscheckFingerprints \
#             --INPUT {wildcards.LIB1}.renamed.vcf \
#             --SECOND_INPUT {wildcards.LIB2}.renamed.vcf \
#             --HAPLOTYPE_MAP {params.HAPMAP} \
#             --OUTPUT fingerprints.txt \
#             --CALCULATE_TUMOR_AWARE_RESULTS false \
#             --CROSSCHECK_BY SAMPLE \
#             --CROSSCHECK_MODE CHECK_ALL_OTHERS
        
#         # Return -e to fail on exit code 1
#         set -e
        
#         # Extract sample columns plus LOD score
#         awk '{{OFS="\t"}} NR>6 {{print $1,$2,$5}}' fingerprints.txt > final_fingerprints.txt
        
#         # Move to permanent location
#         mv final_fingerprints.txt {output}
#     '''


# rule get_singlets_qc_bam:
#     '''
#     splits 10x cellranger bam into three groups of singlet droplets,
#     as defined by the output of freemuxlet
#     '''
#     input: 
#         demux=f"{data_dir}/FREEMUXLET/{{libraryID}}/qc_bam_demux.clust1.samples.gz",
#         cr_bam=f"{data_dir}/CELLRANGER/{{libraryID}}/qc_bam.bam"
#     output: f"{data_dir}/FREEMUXLET/{{libraryID}}/{{N}}-qc_singlets.bam",
#             f"{data_dir}/FREEMUXLET/{{libraryID}}/{{N}}-qc_bam.somalier"
#     params:
#         workdir= f"{data_dir}/FREEMUXLET/{{libraryID}}",
#         tenx_subset_binary=f"{data_dir}/subset-bam_linux",
#         somalier_binary=f"{data_dir}/somalier",
#         somalier_sites=f"{data_dir}/sites.hg38.rna.vcf.gz",
#         REF_FASTA='/fdb/cellranger/refdata-gex-GRCh38-2024-A/fasta/genome.fa'
#     envmodules: 'samtools/1.23'
#     shell:
#         '''
#         cd {params.workdir}
#         {params.tenx_subset_binary} \
#             --bam {input.cr_bam} \
#             --cores {resources.cpus_per_task} \
#             --cell-barcodes {wildcards.N}-qc_bam.singlets \
#             --out-bam {wildcards.N}-qc_singlets.bam
#         samtools index {wildcards.N}-qc_singlets.bam
#         export SOMALIER_SAMPLE_NAME="{wildcards.libraryID}.{wildcards.N}" && \
#         {params.somalier_binary} extract -d qc{wildcards.N}/ --sites {params.somalier_sites} -f {params.REF_FASTA} {wildcards.N}-qc_singlets.bam && \
#         mv qc{wildcards.N}/*.somalier {wildcards.N}-qc_bam.somalier && rmdir qc{wildcards.N}
#         '''


# rule somalier_relate_qc_bam:
#     '''
#     generates relatedness amongst all donor-split bam files
#     '''
#     input: expand(f"{data_dir}/FREEMUXLET/{{libraryID}}/{{N}}-qc_bam.somalier", libraryID=libraries, N=[0,1,2])
#     output: f"{data_dir}/FREEMUXLET/qc-somalier.pairs.tsv"
#     params:
#         workdir= f"{data_dir}/FREEMUXLET",
#         somalier_binary=f"{data_dir}/somalier"
#     shell:
#         '''
#         cd {params.workdir}
#         {params.somalier_binary} relate --output-prefix qc-somalier {input}
#         '''

# rule fingerprints_done:
#     input: get_overlapping_libraries(EXCLUDE_LIBS=bad_libraries)
#     output: f'{data_dir}/FREEMUXLET/fingerprints.done'
#     shell: 'touch {output}'

# checkpoint get_deconvolved_combos:
#     '''
#     Runs R script to deconvolve subpools into their constitutent donors and tissue regions
#     '''
#     input: 
#         f'{data_dir}/syn51753257/AMP-AD_DiverseCohorts_assay_multiome_metadata.csv',
#         f'{data_dir}/FREEMUXLET/fingerprints.done'
#     output: 
#         f'{data_dir}/FREEMUXLET/FINGERPRINTS/deconcolved.tsv'
#     envmodules: 'R/4.3'
#     shell: 'Rscript src/assign-donors.R'


# use rule vireo_single from sc_workflows
# # for Vireo, job runtime and max memory had to be incremented for the final ~20 jobs. They initially
# # completed fine with 6h and 900 GB memory, but a subset of jobs ultimately needed twice those values.
# use rule assign_cell_donors from sc_workflows