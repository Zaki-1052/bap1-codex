#!/bin/bash
# research/reviews/opus_audit/snp_blocks/verify/code/extract_vcf.sh
# Independent extraction (verifier) of hom-ALT PASS biallelic SNPs from one MGP REL-1505 strain VCF.
# Locates GT and FI by name in FORMAT (does not assume positions). Output: chrom pos ref alt (chrom without 'chr').
# Usage: extract_vcf.sh <strain.vcf.gz> <out.tsv.gz>
set -euo pipefail
zcat "$1" | awk 'BEGIN{FS=OFS="\t"} /^#/{next}
 $7!="PASS"{next}
 length($4)!=1 || length($5)!=1 {next}
 { nf=split($9,f,":"); ns=split($10,s,":"); gi=0; fi=0;
   for(i=1;i<=nf;i++){ if(f[i]=="GT")gi=i; if(f[i]=="FI")fi=i }
   if(gi==0||fi==0) next
   if(s[gi]=="1/1" && s[fi]=="1") print $1,$2,$4,$5 }' | gzip -1 > "$2"
