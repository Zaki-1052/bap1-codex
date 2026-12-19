#!/usr/bin/env bash
# investigations/sequence/bismark.sh
# Keep the lab environment read-only. Use the same two controls as the raw strand audit.
set -euo pipefail
source "$(dirname "$0")/../../code/activate.sh"
d="$RESEARCH/investigations/sequence"
cache="$WORK/scratch/sequence/gu/alignment"
ref="$WORK/retained/sequence/controls_linear"
mkdir -p "$cache" "$ref"
cd "$cache"
export HOME="$cache" TMPDIR="$cache"
prefix=(/home/ubuntu/miniconda3/bin/conda run --no-capture-output --prefix /home/ubuntu/miniconda3/envs/emseq_env)
set -x
case $1 in
    index)
        "${prefix[@]}" bismark --version
        "${prefix[@]}" samtools --version
        "${prefix[@]}" bowtie2 --version
        awk '/^>/{keep=($1==">phage_lambda" || $1==">plasmid_puc19c")} keep' \
          "$REPOS/mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa" > "$ref/controls.fa"
        test "$(grep -c '^>' "$ref/controls.fa")" -eq 2
        "${prefix[@]}" bismark_genome_preparation --bowtie2 "$ref"
        ;;
    SRR16892995|SRR13360092)
        run=$1
        "$PY" "$d/prefix_pairs.py" "$run"
        cd "$cache/$run"
        dest="$WORK/retained/sequence/bismark/$run"
        mkdir -p "$dest"
        "${prefix[@]}" bismark --genome_folder "$ref" -X 950 --bam --output_dir "$dest" --temp_dir "$PWD" \
          -1 "${run}_1.fq" -2 "${run}_2.fq"
        "${prefix[@]}" samtools quickcheck "$dest"/*.bam
        cat "$dest"/*report.txt
        rm -- "${run}_1.fq" "${run}_2.fq"
        ;;
    *) echo 'Specify index or a supported ENA run'; exit 2 ;;
esac
