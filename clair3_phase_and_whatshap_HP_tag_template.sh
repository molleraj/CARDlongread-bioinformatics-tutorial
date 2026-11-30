#!/bin/bash
#SBATCH --cpus-per-task=28
#SBATCH --mem=100g
#SBATCH --mail-type=BEGIN,TIME_LIMIT_90,END
#SBATCH --time=6:00:00

module load samtools clair3/1.2.0 whatshap

# set user limits
ulimit -n 32768 -u 32768

# load sample sheet
#NEED TO CHANGE HERE
BASE_DIR=/data/CARDPB/data/cohort
#DEST_DIR=/data/CARD_AUX/LRS_temp/UAB
SAMPLE_SHEET='/data/CARDPB/data/cohort/SCRIPTS/cohort_sample_list_082426.txt'

N=${SLURM_ARRAY_TASK_ID}

SAMPLE_ID=$(sed -n ${N}p $SAMPLE_SHEET | cut -f 1)
# FLOWCELL=$(sed -n ${N}p $SAMPLE_SHEET | cut -f 2)

# debugging output for logs
echo "Job Array #${N}"
echo "SAMPLE_ID ${SAMPLE_ID}"
# echo "FLOWCELL ${FLOWCELL}"

# MODIFY
# SAMPLE_ID="hg002_blood"
# merge sample BAMs if necessary
# samtools merge -@ ${SLURM_CPUS_PER_TASK} -o ${BASE_DIR}/MAPPED_BAM_BQ_FILTERED/${SAMPLE_ID}/${SAMPLE_ID}*.sorted_minimap2_bq10_filtered.bam ${BASE_DIR}/MAPPED_BAM_BQ_FILTERED/${SAMPLE_ID}/${SAMPLE_ID}_P[A-Z]*[0-9]*.sorted_minimap2_bq10_filtered.bam
# samtools index -@ ${SLURM_CPUS_PER_TASK} ${BASE_DIR}/MAPPED_BAM_BQ_FILTERED/${SAMPLE_ID}/${SAMPLE_ID}_${FLOWCELL}.sorted_minimap2_bq10_filtered.bam

BAM="${SAMPLE_ID}.sorted_minimap2_bq10_filtered.bam" # minimap2 aligned BAM
REF_DIR="/data/CARDPB/resources/hg38"
MODEL_DIR="/data/CARDPB/resources/clair3_models"
INDIR="${BASE_DIR}/MAPPED_BAM_MERGED_BQ_FILTERED/"
OUTDIR="${BASE_DIR}/PHASING_PER_SAMPLE/${SAMPLE_ID}"

# mkdir -p ${OUTDIR}

# presets
PLATFORM="ont"
REF="GCA_000001405.15_GRCh38_no_alt_analysis_set.fa"
# MODEL must match that used for methylation calling
MODEL="r1041_e82_400bps_sup_v500"
# MODEL="r1041_e82_400bps_sup_v430" # 5kHz
# MODEL="r1041_e82_400bps_sup_v410" # 4kHz
# already be available in # $CLAIR3_MODELS on biowulf?
# download: https://github.com/nanoporetech/rerio/blob/master/clair3_models/r1041_e82_400bps_sup_v410_model

rm -rf ${OUTDIR}

mkdir -p ${OUTDIR}
cd ${OUTDIR}

# variant calling & phasing
clair3 \
    --bam_fn=${INDIR}/${BAM} \
    --ref_fn=${REF_DIR}/${REF} \
    --threads=${SLURM_CPUS_PER_TASK} \
    --platform=${PLATFORM} \
    --model_path=${MODEL_DIR}/${MODEL} \
    --output=${OUTDIR} \
    --enable_phasing

# haplotagging
whatshap haplotag \
    -r ${REF_DIR}/${REF} \
    --ignore-read-groups \
    --output-threads ${SLURM_CPUS_PER_TASK} \
    -o ${OUTDIR}/${SAMPLE_ID}.phased.bam \
    ${OUTDIR}/phased_merge_output.vcf.gz \
    ${INDIR}/${BAM}

samtools index -@ ${SLURM_CPUS_PER_TASK} ${OUTDIR}/${SAMPLE_ID}.phased.bam

# change permissions so everyone can access it
chmod -R 775 ${OUTDIR}
