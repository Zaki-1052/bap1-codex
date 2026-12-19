# research/reviews/opus_audit/snp_blocks/verify/code/make_position_beds.py
"""Position BEDs used by the verifier's mpileup runs, all filters of sites_v.parquet (build_sites_v.py).
  regional_positions.bed  all union sites not N in the lab reference in chr8:28-75 Mb and chr14:28-35 Mb
  k6_autosomal.bed        autosomal sites ALT in >=6 of 11 classical strains, REF in B6NJ/B10J, not lab-N
  private1.bed            autosomal sites ALT in exactly one classical strain, REF in B6NJ/B10J, not lab-N
(shared11.bed, ref129_chr14.bed and b6nj_private.bed are written by build_sites_v.py.)
These were first run as inline commands during the verification; this file records the same filters.
Usage: python make_position_beds.py <scratch_dir>
"""
import sys
import pandas as pd
W = sys.argv[1]
U = pd.read_parquet(f"{W}/sites_v.parquet")
def bed(d, f):
    d = d.sort_values(["chrom", "pos1"])
    d.assign(s=d.pos1 - 1)[["chrom", "s", "pos1"]].to_csv(f"{W}/{f}", sep="\t", header=False, index=False)
    print(f, len(d))
reg = ((U.chrom == "chr8") & (U.pos1 > 28e6) & (U.pos1 <= 75e6)) | ((U.chrom == "chr14") & (U.pos1 > 28e6) & (U.pos1 <= 35e6))
bed(U[reg & ~U.labN], "regional_positions.bed")
bed(U[(U.n_classical >= 6) & ~U.b6sub_alt & ~U.labN & (U.chrom != "chrX")], "k6_autosomal.bed")
bed(U[(U.n_classical == 1) & ~U.b6sub_alt & ~U.labN & (U.chrom != "chrX")], "private1.bed")
