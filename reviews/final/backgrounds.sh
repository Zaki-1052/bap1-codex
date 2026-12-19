#!/usr/bin/env bash
# reviews/final/backgrounds.sh
# Independent reproductions using bedtools and the unmodified gene tables.
set -euo pipefail
source "$(dirname "$0")/../../code/activate.sh"
folder="$RESEARCH/reviews/final"
beds="${LAB_2:-/data2/rs_256}/workdir/overlap/runs/261206_TAD_chr1chr2_fix/beds"
mask="${LAB_2:-/data2/rs_256}/workdir/Func_annotation_v2/mm10_permutation_mask.bed"
d="$WORK/scratch/source_audit/overlap"
mkdir -p "$d"
bedtools --version
sha256sum "$mask"
printf 'mark\tgroup\trows\twithout_consensus_overlap\n' > "$d/by_mark.tsv"
for name in ATAC K119ub K27ac K27me3
do
    for group in consensus up down
    do
        f="$beds/${name}_${group}.bed"
        sha256sum "$f"
        awk '$1 ~ /^chr([1-9]|1[0-9])$/ {print $0}' "$f" | bedtools intersect -v -a stdin -b "$mask" > "$d/$group.bed"
        test -s "$d/$group.bed"
    done
    for group in up down
    do
        n=$(wc -l < "$d/$group.bed")
        outside=$(bedtools intersect -v -a "$d/$group.bed" -b "$d/consensus.bed" | wc -l)
        printf '%s\t%s\t%s\t%s\n' "$name" "$group" "$n" "$outside" >> "$d/by_mark.tsv"
    done
done
"$MARINER/bin/Rscript" --vanilla - "$d/by_mark.tsv" "$folder" <<'RSCRIPT'
args <- commandArgs(trailingOnly=TRUE)
check <- read.delim(args[1])
print(check)
stopifnot(check$rows[1]==9037,check$without_consensus_overlap[1]==2562,
          check$rows[3]==16412,check$without_consensus_overlap[3]==1735)
d <- file.path(Sys.getenv("REPOS"),"mariner_hi-c","biomodal","downstream","plots","visualizations","tables")
input <- function(s)read.delim(file.path(d,s),quote="",comment.char="")
m <- input("59_quadrant_master.tsv")
g <- input("mecp2_gene_level_correlation.tsv")
c0 <- input("mecp2_coordinated_genes.tsv")
orig <- input("coordinated_changes.tsv")
p <- input("74_pairwise_fisher.tsv")
stopifnot(!anyDuplicated(m$gene),!anyDuplicated(g$gene),!anyDuplicated(c0$gene),
          nrow(g)==9824,all(is.finite(g$dmr_qvalue)),all(g$dmr_qvalue<.05))
print(table(m$gene %in% g$gene, is.finite(m$mecp2_nearest_fdr)))
stopifnot(all((m$gene %in% g$gene)==is.finite(m$mecp2_nearest_fdr)))
up <- with(m,is.finite(mecp2_nearest_fdr)&mecp2_nearest_fdr<.05&
            is.finite(mecp2_mean_fold)&mecp2_mean_fold>0)
yes <- m$gene %in% c0$gene
comparison <- table(positive=up,coordinated=yes)
print(comparison)
exact <- fisher.test(comparison)
print(exact)
print(table(g$dmr_category))
print(table(orig$coordinated_pattern))
stopifnot(nrow(m)==23150, sum(up)==79, sum(yes)==6069,sum(up&yes)==51,
          isTRUE(all.equal(as.numeric(exact$estimate),p$odds_ratio[3],tolerance=1e-6)))
selected <- orig$gene[orig$coordinated_pattern]
stopifnot(length(selected)==6589,all(c0$gene %in% selected))
counts <- data.frame(test=c("Section 59 master","GST table selected for 5mCG","Called both","Coordinated","Exported coordinated",
              "Up label","Coordinated among up","Coordinated among remainder"),
              n=c(nrow(m),nrow(g),nrow(orig),length(selected),sum(yes),sum(up),sum(yes&up),sum(yes&!up)))
write.table(counts,file.path(args[2],"gst_backgrounds.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
print(sessionInfo())
RSCRIPT
cp "$d/by_mark.tsv" "$folder/overlap_inputs.tsv"
