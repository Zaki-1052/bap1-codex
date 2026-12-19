# /data2/codex/research/reviews/opus_audit/provenance/code/igg_regions.py
# For each bigWig: signal sums per chromosome class (autosomes, chrX, chrY, chrM) and in
# Math1-Cre artifact regions (lab blacklist /data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed)
# relative to the +-1 Mb flanks of each region (flank excludes the region). Read-only.
import sys, pyBigWig, numpy as np, datetime
REG = [("chr6",64725000,64735000,"Atoh1_locus"),("chr8",49660000,49835000,"Math1cre_insertion_site"),
       ("chr14",31200000,31300000,"Bap1_region_100kb")]
def ssum(bw, c, s, e):
    ivs = bw.intervals(c, s, e)
    if not ivs: return 0.0
    tot = 0.0
    for a,b,v in ivs:
        a2=max(a,s); b2=min(b,e)
        if b2>a2: tot += (b2-a2)*v
    return tot
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
for p in sys.argv[1:]:
    bw = pyBigWig.open(p)
    ch = bw.chroms()
    sums = {c: ssum(bw, c, 0, L) for c, L in ch.items()}
    auto = sum(v for c, v in sums.items() if c.replace('chr','').isdigit())
    print(f"== {p}")
    print(f"autosome_sum={auto:.6g} chrX/auto={sums.get('chrX',0)/auto:.5f} chrY/auto={sums.get('chrY',0)/auto:.6f} chrM/auto={sums.get('chrM',0)/auto:.6f}")
    for c,s,e,name in REG:
        r = ssum(bw,c,s,e); 
        fl = ssum(bw,c,max(0,s-1_000_000),s)+ssum(bw,c,e,e+1_000_000)
        flen = (s-max(0,s-1_000_000)) + 1_000_000
        dens_r = r/(e-s); dens_f = fl/flen
        print(f"{name} {c}:{s}-{e} region_sum={r:.6g} region_per_auto={r/auto:.3e} density_ratio_region_vs_flank={dens_r/dens_f if dens_f>0 else float('nan'):.3f}")
    bw.close()
