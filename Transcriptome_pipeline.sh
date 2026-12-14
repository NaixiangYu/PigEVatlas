#!/usr/bin/env bash
#PBS -N transcriptome
#PBS -l nodes=1:ppn=20,mem=20gb
# Portable paired-end RNA-seq and ONT cDNA analysis. Run with Bash.
# Usage: bash transcriptome_pipeline.sh [both|short|long] [samples.tsv]
# PBS/Torque: qsub -t 1-3 transcriptome_pipeline.sh (one-based data rows).
# Set MODE, SAMPLES and other overrides via the environment or qsub -v.
# Paths are absolute or relative to the launch/PBS submission directory.
# The manifest has four TAB-separated columns. Use '-' for absent libraries.
# Create an example with: bash transcriptome_pipeline.sh --example > samples.tsv
# R1 is the forward mate. In the old two-line list R1 was the SECOND line.
# Use matching genome builds for the FASTA, GTF, BED and both indexes.
# Supply a HISAT2 index prefix (no .1.ht2 suffix), a minimap2 splice index
# (originally k=14), and a BED12 junction annotation.
# Tools are resolved through PATH. Optional isolated environments:
# PYCHOPPER_ENV=pychopper ISOQUANT_ENV=isoquant bash transcriptome_pipeline.sh long
# STRINGTIE_SIF=/path/to/stringtie.sif enables Singularity instead of native StringTie.
# Results: results/<sample>/{short,long}/. Existing branch outputs are protected.
set -euo pipefail
die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
case ${1:-} in
  --example) printf 'sample\tR1\tR2\tONT\nS01\treads/S01_R1.fq.gz\treads/S01_R2.fq.gz\treads/S01.fastq.gz\nS02\treads/S02_R1.fq.gz\treads/S02_R2.fq.gz\t-\nS03\t-\t-\treads/S03.fastq.gz\n'; exit 0 ;;
  -h|--help) sed -n '4,18p' "$0"; exit 0 ;;
esac
if [[ -n ${PBS_O_WORKDIR:-} ]]; then cd "$PBS_O_WORKDIR"; fi
mode=${1:-${MODE:-both}}
samples=${2:-${SAMPLES:-samples.tsv}}
case "$mode" in both|short|long) ;; *) die "Expected both, short or long";; esac
[[ $# -le 2 ]] || die "See --help"
ref=${REF_DIR:-reference}
gtf=${GTF:-$ref/annotation.gtf}
fasta=${FASTA:-$ref/genome.fa}
hisat=${HISAT_INDEX:-$ref/hisat2/genome}
mmi=${MINIMAP_INDEX:-$ref/genome.mmi}
bed=${JUNCTION_BED:-$ref/junctions.bed}
out=${OUT_DIR:-results}
row=${ROW:-${PBS_ARRAY_INDEX:-${PBS_ARRAYID:-all}}}
threads=${THREADS:-${PBS_NP:-10}}
if [[ -z ${THREADS:-} && -n ${PBS_NODEFILE:-} ]]; then
  threads=$(awk 'END {print NR}' "$PBS_NODEFILE")
fi
[[ $threads =~ ^[1-9][0-9]*$ ]] || die "Invalid thread count"
[[ $row == all || $row =~ ^[1-9][0-9]*$ ]] || die "Use one-based row numbers"
require_file() { [[ -f $1 && -r $1 && -s $1 ]] || die "Missing, unreadable or empty file: $1"; }
require_tool() { command -v "$1" >/dev/null || die "Missing executable: $1"; }
# Accept either a Conda environment name or a path to an environment.
run_env() {
  local env_name=$1
  shift
  case "$env_name" in
    '') "$@" ;;
    */*) conda run -p "$env_name" "$@" ;;
    *) conda run -n "$env_name" "$@" ;;
  esac
}
require_file "$samples"
require_file "$gtf"
require_tool samtools
scratch=$(mktemp -d "${TMPDIR:-/tmp}/transcriptome.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
trap 'exit 130' INT TERM
# Validate the entire manifest before starting any sample. Ignore comments and blanks.
awk -F '\t' '
  {sub(/\r$/, "")}
  /^#/ || /^[[:space:]]*$/ {next}
  !header++ {if ($0!="sample\tR1\tR2\tONT") exit 1; next}
  NF!=4 || $1 !~ /^[A-Za-z0-9_][A-Za-z0-9_.-]*$/ || seen[$1]++ ||
  $2=="" || $3=="" || $4=="" || (($2=="-")!=($3=="-")) ||
  ($2=="-" && $4=="-") || ($2!="-" && $2==$3) {exit 1}
  {print}
' "$samples" > "$scratch/list" || die "Invalid header, sample ID or read columns. See --example"

short_reads() {
  local id=$1 r1=$2 r2=$3 dest=$4 tmp=$scratch/short_$1 bam prefix suffix i
  require_file "$r1"; require_file "$r2"
  require_tool fastp; require_tool hisat2
  suffix=ht2
  if [[ -f $hisat.1.ht2l ]]; then suffix=ht2l; fi
  for i in {1..8}; do require_file "$hisat.$i.$suffix"; done
  if [[ -n ${STRINGTIE_SIF:-} ]]; then
    require_tool singularity; require_file "$STRINGTIE_SIF"
  else
    require_tool stringtie
  fi
  mkdir "$dest" || die "Cannot create $dest. Choose a fresh OUT_DIR."
  mkdir "$tmp"
  prefix=$dest/$id
  bam=$tmp/sorted.bam
  # Keep QC reports and discard temporary reads and alignments after quantification.
  fastp -i "$r1" -I "$r2" -o "$tmp/R1.fq.gz" -O "$tmp/R2.fq.gz" \
    --thread "$threads" -h "$prefix.fastp.html" -j "$prefix.fastp.json"
  hisat2 -x "$hisat" --dta -p "$threads" -1 "$tmp/R1.fq.gz" -2 "$tmp/R2.fq.gz" \
    2> "$prefix.hisat2.log" | samtools sort -T "$tmp/sort" -o "$bam" -
  samtools flagstat "$bam" > "$prefix.flagstat.txt"
  # Quantify annotated transcripts only. Bind absolute paths for the container.
  local -a cmd
  cmd=(stringtie)
  if [[ -n ${STRINGTIE_SIF:-} ]]; then
    tmp=$(cd "$tmp" && pwd -P)
    dest=$(cd "$dest" && pwd -P)
    prefix=$dest/$id
    bam=$tmp/sorted.bam
    cmd=(singularity exec -B "$tmp:$tmp" -B "$dest:$dest" "$STRINGTIE_SIF" stringtie)
  fi
  cp "$gtf" "$tmp/ref.gtf"
  "${cmd[@]}" -G "$tmp/ref.gtf" -e -p "$threads" -o "${prefix}_asm_transcript.gtf" \
    -A "${prefix}_gene_abund.tab" -C "${prefix}_full_cov_refs.gtf" -l "$id" "$bam"
  rm -rf -- "$tmp"
  touch "$dest/.complete"
}

long_reads() {
  local id=$1 reads=$2 dest=$3 bam=$3/$1.bam
  require_file "$reads"; require_file "$mmi"; require_file "$bed"; require_file "$fasta"
  require_tool minimap2
  if [[ -n ${PYCHOPPER_ENV:-} ]]; then require_tool conda; else require_tool pychopper; fi
  if [[ -n ${ISOQUANT_ENV:-} ]]; then require_tool conda; else require_tool isoquant.py; fi
  mkdir "$dest" || die "Cannot create $dest. Choose a fresh OUT_DIR."
  # Classify ONT cDNA reads and retain the original diagnostic outputs.
  run_env "${PYCHOPPER_ENV:-}" pychopper -r "$dest/report.pdf" -u "$dest/unclassified.fq" \
    -w "$dest/rescued.fq" -t "$threads" "$reads" "$dest/full_length_output.fq"
  # Stream spliced alignments to samtools without writing a large SAM file.
  minimap2 -a -x splice --secondary=yes -Y --MD -t "$threads" --junc-bed "$bed" \
    "$mmi" "$dest/full_length_output.fq" 2> "$dest/minimap2.log" |
    samtools sort -T "$scratch/ont_sort" -o "$bam" -
  samtools index "$bam"
  # Use a private reference copy so concurrent array tasks do not share index writes.
  if [[ ! -e $scratch/ref.fa ]]; then
    cp "$fasta" "$scratch/ref.fa"
    cp "$gtf" "$scratch/ref.gtf"
  fi
  run_env "${ISOQUANT_ENV:-}" isoquant.py -d nanopore --bam "$bam" \
    --reference "$scratch/ref.fa" --complete_genedb --genedb "$scratch/ref.gtf" \
    --output "$dest/isoquant" --threads "$threads"
  touch "$dest/.complete"
}

# Run available libraries independently. No cross-platform merging of abundances.
n=0
runs=0
while IFS=$'\t' read -r id r1 r2 ont; do
  n=$((n+1))
  [[ $row == all || $row == "$n" ]] || continue
  mkdir -p "$out/$id"
  if [[ $mode != long && $r1 != - ]]; then
    echo "[$id] Short-read quantification"
    short_reads "$id" "$r1" "$r2" "$out/$id/short" </dev/null
    runs=$((runs+1))
  fi
  if [[ $mode != short && $ont != - ]]; then
    echo "[$id] ONT transcript analysis"
    long_reads "$id" "$ont" "$out/$id/long" </dev/null
    runs=$((runs+1))
  fi
done < "$scratch/list"
[[ $runs -gt 0 ]] || die "No matching libraries for mode=$mode and row=$row"
echo "Completed $runs analysis branch(es). Results: $out"
