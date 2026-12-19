# research/reviews/opus_audit/ring1b_propagation/code/core_enrichment.py
"""Approximate enrichment of the Bap1 core and flanks over genome-wide fragment density (MAPQ>=30 fragments with
duplicates from deletion_counts_dedup.tsv over MAPQ>=15 library totals; a common genome size of 2.0e9 bp is used, so
values compare libraries, not absolute enrichment). Quiet and H3K27me3-only enrichment from other_assays."""
import datetime
import pandas as pd
print(datetime.datetime.now(datetime.UTC).isoformat())
d = pd.read_csv('results/deletion_counts_dedup.tsv', sep='\t').set_index('library')
ls = {'Ring1Bctrl1': 19577926, 'Ring1Bmut1': 21692829, 'Ring1Bctrl2': 19048979, 'Ring1Bmut2': 14371700,
      'Ring1Bctrl3': 23249983, 'Ring1Bmut3': 10491221, 'Ring1Bctrl4': 6088456, 'Ring1Bmut4': 6770036}  # logs/heldout.log
oa = pd.read_csv('/data2/codex/research/investigations/ub_composition/other_assays/results/library_enrichment.tsv', sep='\t')
oa = oa[(oa.assay == 'RING1B_adult') & (oa.dedup == 'unique') & (oa.route == 'pairs')].set_index('sample')
for lib in d.index:
    g = ls[lib] / 2.0e9
    print(f"{lib:12s} core_enrich {d.loc[lib,'core_all']/2705/g:5.2f} flank_enrich {d.loc[lib,'flank_all']/15433/g:5.2f} "
          f"quiet_enrich {oa.loc[lib,'e_quiet']:.2f} me3_only_enrich {oa.loc[lib,'e_me3_only']:.2f}")
