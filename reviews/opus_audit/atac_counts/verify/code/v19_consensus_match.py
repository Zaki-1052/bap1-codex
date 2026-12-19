# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v19_consensus_match.py
# AC4 lead: how many of the 75,867 full-peak DiffBind regions are reproduced exactly by the lab's
# mariner_hi-c/peaks/atac_seq/consensus_*.bed files (generate_consensus.sh: per-genotype >=2-replicate
# multiinter, merge, then union of control and mutant)? Table coords are 1-based closed -> BED start = Peak_Start-1.
import pandas as pd
P = "/data2/rs_256/hic/cool/mariner_hi-c/peaks/atac_seq/"
t = pd.read_csv("/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt",
                sep="\t", usecols=["Peak_Chr", "Peak_Start", "Peak_End"])
for off in (1, 0):
    keys = set(zip(t.Peak_Chr, t.Peak_Start - off, t.Peak_End))
    for f in ["consensus_all.bed", "consensus_all_combined.bed", "consensus_all_500bp.bed", "consensus_control_all.bed", "consensus_mutant_all.bed"]:
        b = pd.read_csv(P + f, sep="\t", header=None, usecols=[0, 1, 2])
        k = set(zip(b[0], b[1], b[2]))
        print(f"start offset -{off}: {f}: {len(b)} rows; table regions reproduced exactly {len(keys & k)} / {len(keys)}")
