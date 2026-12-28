#!/usr/bin/env bash
# WES preprocessing and variant calling for one paired-end sample (PDX or PBMC):
# FastQC -> Trimmomatic -> BWA-MEM -> XenofilteR (PDX) -> MarkDuplicates ->
# read groups -> indel realignment -> BQSR -> HS metrics -> VarScan -> ANNOVAR
set -euo pipefail

# Tool locations (override with environment variables if needed)
TRIMMOMATIC_JAR="${TRIMMOMATIC_JAR:-/risapps/rhel7/trimmomatic/0.39/trimmomatic-0.39.jar}"
GATK3_JAR="${GATK3_JAR:-/risapps/rhel7/gatk/3.7/GenomeAnalysisTK.jar}"
GATK4_SIF="${GATK4_SIF:-/rsrch3/home/lym_myl_rsch/vravanmehr/WES_gatk3/gatk_4.1.9.0.sif}"
VARSCAN_JAR="${VARSCAN_JAR:-/risapps/noarch/varscan/2.4.2/VarScan.v2.4.2.jar}"
ANNOVAR_DB="${ANNOVAR_DB:-/risapps/rhel7/annovar/2019.10.24/humandb_hg38}"
VEP_CACHE="${VEP_CACHE:-/rsrch3/scratch/reflib/REFLIB_data/ensembl-vep-v101}"

threads=8
run_genotyper=false
run_vep=false

usage() {
    cat <<USAGE
Usage: $0 -1 R1.fastq.gz -2 R2.fastq.gz -s SAMPLE -o OUTDIR -i INPUTDIR
          -m PDX|PBMC -x Nimblegen|IDT|SHM [-M MOUSE_BWA_PREFIX]
          [-t THREADS] [-u] [-v]

  -M  mouse BWA index prefix (required for PDX)
  -t  threads (default: 8)
  -u  also run GATK UnifiedGenotyper
  -v  also annotate with VEP
USAGE
    exit 1
}

die() { echo "Error: $*" >&2; exit 1; }
log() { echo "[$(date '+%F %T')] $*"; }

read1="" read2="" sample="" outdir="" input_dir="" model="" capture="" mouse_index=""
while getopts "1:2:s:o:i:m:x:M:t:uvh" opt; do
    case "$opt" in
        1) read1=$OPTARG ;;
        2) read2=$OPTARG ;;
        s) sample=$OPTARG ;;
        o) outdir=$OPTARG ;;
        i) input_dir=$OPTARG ;;
        m) model=$OPTARG ;;
        x) capture=$OPTARG ;;
        M) mouse_index=$OPTARG ;;
        t) threads=$OPTARG ;;
        u) run_genotyper=true ;;
        v) run_vep=true ;;
        *) usage ;;
    esac
done

for value in "$read1" "$read2" "$sample" "$outdir" "$input_dir" "$model" "$capture"; do
    [[ -n $value ]] || usage
done

case "$model" in
    PDX)  [[ -n $mouse_index ]] || die "PDX samples need -M" ;;
    PBMC) ;;
    *)    die "-m must be PDX or PBMC" ;;
esac

case "$capture" in
    Nimblegen)
        bait=hglft_genome_9ea6_27a6c0_primary_target_hg38
        target=hglft_genome_3d975_26b980_capture_target_hg38 ;;
    IDT)
        bait=xgen-exome-hyb-panel-v2-probes-hg38
        target=xgen-exome-hyb-panel-v2-targets-hg38 ;;
    SHM)
        bait=hglft_genome_29a24_5e4660
        target=hglft_genome_29a24_5e4660 ;;
    *) die "-x must be Nimblegen, IDT or SHM" ;;
esac

ref="$input_dir/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"
dict="${ref%.fasta}.dict"
bwa_human="$ref.64"
known="$input_dir/resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
adapters="$input_dir/TruSeq3-PE-2.fa"

# Check inputs and tools before hours of computing
for f in "$read1" "$read2" "$ref" "$ref.fai" "$dict" "$known" "$known.tbi" "$adapters" \
         "$input_dir/$bait.bed" "$input_dir/$target.bed" "$bwa_human.bwt" \
         "$TRIMMOMATIC_JAR" "$GATK3_JAR" "$GATK4_SIF" "$VARSCAN_JAR"; do
    [[ -f $f ]] || die "file not found: $f"
done
tools=(fastqc java bwa samtools singularity convert2annovar.pl table_annovar.pl annotate_variation.pl)
if [[ $model == PDX ]]; then
    [[ -f $mouse_index.bwt ]] || die "mouse BWA index not found: $mouse_index"
    tools+=(Rscript)
fi
if $run_vep; then tools+=(vep); fi
for tool in "${tools[@]}"; do
    command -v "$tool" >/dev/null || die "$tool is not on PATH"
done
[[ -n ${PICARDHOME:-} ]] || die "PICARDHOME is not set"

picard() { java -jar "$PICARDHOME/picard.jar" "$@"; }
gatk3()  { java -jar "$GATK3_JAR" "$@"; }
gatk4()  { singularity run "$GATK4_SIF" gatk "$@"; }

sample_dir="$outdir/$sample"
trim_dir="$sample_dir/output_trimmomatic"
dup_dir="$sample_dir/remove_duplicates"
interval_dir="$sample_dir/target_interval"
realign_dir="$sample_dir/indel_realign"
recal_dir="$sample_dir/base_recalibration"
final_dir="$sample_dir/after_base_recalibration"
var_dir="$sample_dir/variant_calling_varscan"
merged_dir="$sample_dir/combined_variants_varscan"
mkdir -p "$trim_dir" "$dup_dir" "$interval_dir" "$realign_dir" "$recal_dir" \
         "$final_dir" "$var_dir" "$merged_dir" "$sample_dir/metrics" \
         "$sample_dir/mpileup" "$outdir/annotation" "$outdir/gene_annotation_annovar"

# ---------- QC and trimming ----------
run_fastqc() {
    local out=$1
    shift
    mkdir -p "$out"
    fastqc -o "$out" "$@"
    rm -f "$out"/*.zip
}

paired_1="$trim_dir/paired_${sample}_1.fastq.gz"
paired_2="$trim_dir/paired_${sample}_2.fastq.gz"
unpaired_1="$trim_dir/unpaired_${sample}_1.fastq.gz"
unpaired_2="$trim_dir/unpaired_${sample}_2.fastq.gz"

log "FastQC on raw reads"
run_fastqc "$sample_dir/output_fastqc" "$read1" "$read2"

log "Trimming"
java -jar "$TRIMMOMATIC_JAR" PE -threads "$threads" \
    "$read1" "$read2" "$paired_1" "$unpaired_1" "$paired_2" "$unpaired_2" \
    "ILLUMINACLIP:${adapters}:2:30:10" LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
rm -f "$unpaired_1" "$unpaired_2"
run_fastqc "$trim_dir/output_fastqc" "$paired_1" "$paired_2"

# ---------- Alignment ----------
bwa_map() {    # usage: bwa_map INDEX_PREFIX OUTPUT_BAM
    mkdir -p "$(dirname "$2")"
    bwa mem -t "$threads" "$1" "$paired_1" "$paired_2" | samtools sort -@ "$threads" -o "$2" -
}

human_bam="$sample_dir/output_alignment_human/${sample}_human_aligned.bam"
log "Aligning to human"
bwa_map "$bwa_human" "$human_bam"
dedup_input="$human_bam"

if [[ $model == PDX ]]; then
    mouse_bam="$sample_dir/output_alignment_mouse/${sample}_mouse_aligned.bam"
    log "Aligning to mouse"
    bwa_map "$mouse_index" "$mouse_bam"

    log "Filtering mouse reads with XenofilteR"
    xeno_dir="$sample_dir/output_xenofilter"
    mkdir -p "$xeno_dir" "$sample_dir/sorted_filtered_bam"
    cat > "$xeno_dir/Xenofilter.R" <<RSCRIPT
library(XenofilteR)
bp.param <- SnowParam(workers=${threads}, type="SOCK")
sample.list <- data.frame(graft.bam="${human_bam}", host.bam="${mouse_bam}")
XenofilteR(sample.list, destination.folder="${xeno_dir}", bp.param=bp.param)
RSCRIPT
    Rscript "$xeno_dir/Xenofilter.R"

    filtered="$xeno_dir/Filtered_bams/${sample}_human_aligned_Filtered.bam"
    dedup_input="$sample_dir/sorted_filtered_bam/sorted_${sample}_filtered_human.bam"
    samtools sort -@ "$threads" -o "$dedup_input" "$filtered"
    rm -f "$filtered"
fi

# ---------- Duplicates and read groups ----------
dedup_bam="$dup_dir/${sample}_removed_duplicates.bam"
rg_bam="$dup_dir/${sample}_removed_duplicates_RG.bam"

log "Removing duplicates"
picard MarkDuplicates I="$dedup_input" O="$dedup_bam" \
    M="$dup_dir/${sample}_marked_dup_metrics.txt" REMOVE_DUPLICATES=true
rm -f "$dedup_input"

log "Adding read groups"
# Illumina header: @instrument:run:flowcell:lane:tile:x:y read:filtered:control:index
read -r header < <(zcat "$paired_1")
IFS=':' read -r -a fields <<< "${header#@}"
(( ${#fields[@]} >= 10 )) || die "unexpected FASTQ header: $header"
rg_id="${fields[0]}_${fields[1]}_${fields[2]}_${fields[3]}"
rg_pu="${rg_id}_${fields[9]}"

picard AddOrReplaceReadGroups I="$dedup_bam" O="$rg_bam" \
    RGID="$rg_id" RGLB="$rg_pu" RGPL=Illumina RGPU="$rg_pu" RGSM="$sample"
rm -f "$dedup_bam"
samtools index "$rg_bam"

# ---------- Indel realignment and BQSR ----------
intervals="$interval_dir/realigner.intervals"
realigned="$realign_dir/${sample}_indel_realigned.bam"
recal_table="$recal_dir/recal_data.table"
final_bam="$final_dir/applied_bqsr.bam"

log "Indel realignment"
gatk3 -T RealignerTargetCreator -R "$ref" -I "$rg_bam" -known "$known" -o "$intervals"
gatk3 -T IndelRealigner -R "$ref" -I "$rg_bam" -known "$known" \
    -targetIntervals "$intervals" -o "$realigned"
rm -f "$rg_bam" "$rg_bam.bai"

log "Base quality score recalibration"
gatk4 BaseRecalibrator -I "$realigned" -R "$ref" --known-sites "$known" -O "$recal_table"
gatk4 ApplyBQSR -I "$realigned" -R "$ref" --bqsr-recal-file "$recal_table" -O "$final_bam"
rm -f "$realigned" "${realigned%.bam}.bai"

# ---------- Capture metrics ----------
make_interval() {    # converts NAME.bed to NAME.interval once
    local base="$input_dir/$1"
    [[ -s $base.interval ]] && return 0
    picard BedToIntervalList I="$base.bed" O="$base.interval" SD="$dict"
}

log "Capture metrics ($capture)"
make_interval "$bait"
make_interval "$target"
picard CollectHsMetrics I="$final_bam" O="$sample_dir/metrics/${sample}_output_hs_matrix.txt" \
    R="$ref" BAIT_INTERVALS="$input_dir/$bait.interval" \
    TARGET_INTERVALS="$input_dir/$target.interval"

# ---------- Variant calling ----------
mpileup="$sample_dir/mpileup/${sample}.mpileup"
snp_vcf="$var_dir/${sample}_snp_variants.vcf"
indel_vcf="$var_dir/${sample}_indel_variants.vcf"
snp_fixed="$var_dir/${sample}_corrected_snp_variants.vcf"
indel_fixed="$var_dir/${sample}_corrected_indel_variants.vcf"

log "Calling variants with VarScan"
samtools mpileup -B -f "$ref" -q 10 -o "$mpileup" "$final_bam"
java -jar "$VARSCAN_JAR" mpileup2snp "$mpileup" --p-value 0.05 --output-vcf 1 --variants > "$snp_vcf"
java -jar "$VARSCAN_JAR" mpileup2indel "$mpileup" --p-value 0.05 --output-vcf 1 --variants > "$indel_vcf"

# Remove records whose REF allele GATK does not accept (e.g. "Y"), keeping the header
awk -F'\t' '/^#/ || $4 ~ /^[ACGT]$/' "$snp_vcf" > "$snp_fixed"
awk -F'\t' '/^#/ || $4 != "Y"' "$indel_vcf" > "$indel_fixed"

indel_dict_vcf="$var_dir/indel_variants_replacedcontiglines.vcf"
snp_dict_vcf="$var_dir/snp_variants_replacedcontiglines.vcf"
gatk4 UpdateVCFSequenceDictionary -V "$indel_fixed" --source-dictionary "$final_bam" \
    --output "$indel_dict_vcf" --replace true
gatk4 UpdateVCFSequenceDictionary -V "$snp_fixed" --source-dictionary "$final_bam" \
    --output "$snp_dict_vcf" --replace true

merged="$merged_dir/${sample}_combined_varscan_variants.vcf"
picard MergeVcfs I="$indel_dict_vcf" I="$snp_dict_vcf" O="$merged"

if $run_genotyper; then
    log "UnifiedGenotyper"
    mkdir -p "$sample_dir/unified_genotyper_variants"
    gatk3 -T UnifiedGenotyper -R "$ref" -I "$final_bam" -glm BOTH \
        -o "$sample_dir/unified_genotyper_variants/${sample}_unified_genotyper.vcf"
fi

# ---------- Annotation ----------
log "Annotating with ANNOVAR"
avinput="$merged_dir/${sample}_combined_varscan_variants.avinput"
convert2annovar.pl -format vcf4 "$merged" -includeinfo > "$avinput"
table_annovar.pl "$avinput" "$ANNOVAR_DB/" -buildver hg38 \
    -out "$outdir/annotation/${sample}_annotations" -remove \
    -protocol refGene,cytoBand,exac03,avsnp147,dbnsfp30a -operation g,r,f,f,f \
    -nastring . -csvout -polish
annotate_variation.pl -geneanno --separate -dbtype refGene -buildver hg38 \
    "$avinput" -out "$outdir/gene_annotation_annovar/${sample}_gene_annotations" "$ANNOVAR_DB/"

if $run_vep; then
    log "Annotating with VEP"
    mkdir -p "$outdir/annotation_vep"
    vep -i "$merged" -o "$outdir/annotation_vep/${sample}_annotations_vep.txt" \
        --dir_cache "$VEP_CACHE" --assembly GRCh38 --offline --fork "$threads" \
        --species homo_sapiens --everything --force_overwrite
fi

log "Done: $sample"
