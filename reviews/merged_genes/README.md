<!-- reviews/merged_genes/README.md -->
# Checking the unit of the H3K27me1 gene analysis

Using the [identified sources](../../investigations/polycomb/results/h3k27me1_sources.tsv), I [clustered](check.py) the 45,769 original RefSeq transcripts with bioframe 0.8.0. Every interval of the v2 DiffBind table matched one of the resulting unstranded unions. The BED coding span is empty for all and only the NR_ records. After removing chrM, 2,519/20,519 intervals have no coding span. Of those, 37 are among the 344 decreases and 4 among the 458 increases. [Verified counts](checked.tsv) · [Log](../../logs/me1_merged_recheck.log)

This agrees with the [delegate's reconstruction](../../investigations/polycomb/manuscript.md) and with the totals printed in the archived figure. The original plotting script is still unidentified. A label such as “20,519 merged RefSeq intervals” would describe this table more accurately than “protein coding genes”. The caveat is specific to the underlying table. This does not assess whether the locus examples illustrate real changes.
