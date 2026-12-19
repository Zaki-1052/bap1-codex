# Archived exact RNA measurements for the 131,550 DNA trajectory tiles

Each file corresponds to one original adult nuclear RNA BAM and contains three compressed NumPy arrays.

- n is the number of qualifying unique fragment query names overlapping each central 500 bp genomic tile by at least one aligned reference base. Shape (131550, 2).
- j is the number of qualifying fragments with a splice junction endpoint in that tile, requiring at least 8 contiguous aligned reference bases adjacent to the junction in a read. Shape (131550, 2).
- b gives aligned reference base counts, unioning overlapping mates of a fragment. Shape (131550, 2, 16). The 16 consecutive nonoverlapping 250 bp bins span the 4 kb window from −2 kb to +2 kb around the central tile center. The central 500 bp tile is bins 7 and 8 with zero-based indexing.

The strand axis is plus, minus on the inferred RNA source strand. Rows follow the exact ordering of the original [DNA panel](../../../acquisition/results/windows.parquet) and the zero-based row IDs in [tile context](../tile_context.tsv.gz). Counts are integers and unnormalized. The two 250 bp bins covering the tile have positive summed bases iff the tile has a positive fragment count on the same strand. A splice endpoint may fall on a boundary where the fragment has aligned bases only on one side. Adjacent RNA profile bins may recur in different central tile records; central 500 bp tile memberships do not overlap. The [checksums](../tile_array_manifest.tsv) agree with the original extraction audit in [tile BAM inputs](../tile_bam_inputs.json). These files are sufficient to recompute the broad RNA summaries with the original panel and sample normalization table without reading the BAMs.

The complete source and commands are in [methods](../../methods.md).
