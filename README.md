# WES preprocessing and variant calling

`WES_process.sh` processes one paired-end WES sample, either PDX or PBMC.

## Steps

1. FastQC, trimming (Trimmomatic), FastQC again
2. Alignment to human with BWA-MEM
3. PDX only: alignment to mouse and removal of mouse reads (XenofilteR)
4. Duplicate removal and read groups (Picard)
5. Indel realignment (GATK 3.7) and base recalibration (GATK 4.1.9.0)
6. Capture metrics (Picard CollectHsMetrics)
7. SNP and indel calling (VarScan), filtering and merging
8. Annotation (ANNOVAR; optionally VEP)

## Requirements

On `PATH`: `fastqc`, `java`, `bwa`, `samtools`, `singularity`, `convert2annovar.pl`, `table_annovar.pl`, `annotate_variation.pl`. PDX also needs `Rscript` with the `XenofilteR` package. `-v` needs `vep`.

Set `PICARDHOME` to the folder containing `picard.jar`.

The defaults for these paths match the original code. Override them with environment variables if needed:

| Variable | Points to |
|---|---|
| `TRIMMOMATIC_JAR` | Trimmomatic jar |
| `GATK3_JAR` | GATK 3.7 jar |
| `GATK4_SIF` | GATK 4.1.9.0 Singularity image |
| `VARSCAN_JAR` | VarScan jar |
| `ANNOVAR_DB` | ANNOVAR hg38 database folder |
| `VEP_CACHE` | VEP cache folder |

## Reference files

The input folder (`-i`) must contain:

- `resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta`, its `.fai` and `.dict`
- The BWA index of that FASTA, with the prefix ending in `.fasta.64`
- `resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz` and its `.tbi`
- `TruSeq3-PE-2.fa`
- The BED files for your capture kit:

| `-x` | Bait BED | Target BED |
|---|---|---|
| `Nimblegen` | `hglft_genome_9ea6_27a6c0_primary_target_hg38.bed` | `hglft_genome_3d975_26b980_capture_target_hg38.bed` |
| `IDT` | `xgen-exome-hyb-panel-v2-probes-hg38.bed` | `xgen-exome-hyb-panel-v2-targets-hg38.bed` |
| `SHM` | `hglft_genome_29a24_5e4660.bed` | same file |

`.interval` files are created from the BED files on first use, so the input folder must be writable then.

PDX samples also need a mouse BWA index, given as a prefix with `-M`.

## Usage

```bash
chmod +x WES_process.sh

# PDX sample
./WES_process.sh -1 T1_R1.fastq.gz -2 T1_R2.fastq.gz -s T1 \
  -o results -i refs -m PDX -M refs/mouse_genome -x IDT -t 16

# PBMC sample
./WES_process.sh -1 N1_R1.fastq.gz -2 N1_R2.fastq.gz -s N1 \
  -o results -i refs -m PBMC -x IDT -t 16
```

| Option | Meaning | Default |
|---|---|---|
| `-1`, `-2` | Gzipped FASTQ files with Illumina read headers | required |
| `-s` | Sample name | required |
| `-o` | Output folder | required |
| `-i` | Reference input folder | required |
| `-m` | `PDX` or `PBMC` | required |
| `-x` | `Nimblegen`, `IDT` or `SHM` | required |
| `-M` | Mouse BWA index prefix | required for PDX |
| `-t` | Threads | 8 |
| `-u` | Also run UnifiedGenotyper | off |
| `-v` | Also annotate with VEP | off |
| `-h` | Show help | |

## Main outputs

| Path under the output folder | Contents |
|---|---|
| `<sample>/after_base_recalibration/applied_bqsr.bam` | Final BAM |
| `<sample>/metrics/` | Capture metrics |
| `<sample>/combined_variants_varscan/` | Merged VCF |
| `annotation/`, `gene_annotation_annovar/` | ANNOVAR results |
| `annotation_vep/` | VEP results (`-v`) |

## Notes

- The script stops at the first failed step. A rerun starts from the beginning.
- Each sample is called on its own, so tumor variants include germline variants.
