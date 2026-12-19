# research/reviews/opus_audit/gst_runs/code/count_regions.py
"""Count read pairs in sampled regions of the four MeCP2-GST DiffBind tables.

Purpose: library identity. For each of the 30 GST-MeCP2 BAMs on EC2, count
unique read names (proper pairs, MAPQ >= 15, primary alignments) overlapping a
random sample of regions drawn from each table. A table column that comes from
BAM b should then have a near-constant ratio normalized/raw across regions.

Inputs are read-only lab files. Run as three shards (argv: shard index, shard
count) because the sandbox forbids multiprocessing semaphores; then run with
argv 'merge'. Output: results/region_counts.tsv.gz, results/bam_libsizes.tsv.
Seed fixed. Shard outputs go to the scratch folder.
"""
import sys, time, gzip
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

OUT = Path(__file__).resolve().parents[1] / 'results'
BAMDIR = Path('/data2/rs_256/workdir/aligned.aug10/sorted')
DPA = Path('/data2/rs_256/workdir/DPA/MeCP2')
TABLES = {
    'feb': Path('/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt'),
    'aug': DPA / '260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt',
    'agectrl': DPA / 'MeCP2_ctrl_adultvsyoung/MeCP2_ctrl_adultvsyoung_diffbind_results.txt',
    'agemut': DPA / 'MeCP2_mut_adultvsyoung/MeCP2_mut_adultvsyoung_diffbind_results.txt',
}
AUTO = [f'chr{i}' for i in range(1, 20)]
N_PER_TABLE = 2000
SEED = 20261219
MINQ = 15


def sample_regions():
    rng = np.random.default_rng(SEED)
    parts = []
    for name, path in TABLES.items():
        d = pd.read_csv(path, sep='\t', usecols=['seqnames', 'start', 'end'], low_memory=False)
        d = d[d.seqnames.isin(AUTO)].reset_index(drop=True)
        idx = np.sort(rng.choice(len(d), N_PER_TABLE, replace=False))
        s = d.iloc[idx].copy()
        s['table'] = name
        parts.append(s)
    return pd.concat(parts, ignore_index=True)


def count_bam(args):
    bam, regions = args
    t0 = time.time()
    counts = np.zeros(len(regions), dtype=np.int64)
    with pysam.AlignmentFile(str(bam)) as f:
        for i, (c, s, e) in enumerate(zip(regions.seqnames, regions.start, regions.end)):
            names = set()
            # DiffBind/GRanges coordinates in these tables are 1-based closed.
            for r in f.fetch(c, int(s) - 1, int(e)):
                if r.is_unmapped or r.is_secondary or r.is_supplementary:
                    continue
                if not r.is_proper_pair or r.mapping_quality < MINQ:
                    continue
                names.add(r.query_name)
            counts[i] = len(names)
        stats = f.get_index_statistics()
        mapped = sum(x.mapped for x in stats)
        mapped_auto = sum(x.mapped for x in stats if x.contig in AUTO)
    return bam.name, counts, mapped, mapped_auto, time.time() - t0


SCRATCH = Path('/data2/codex/work/scratch/opus_audit/gst_runs')


def main(shard, nshard):
    regions = sample_regions()
    bams = sorted(BAMDIR.glob('*GST-MeCP2*_aligned_reads.bam'))
    assert len(bams) == 30, len(bams)
    mine = bams[shard::nshard]
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'shard', shard, 'regions', len(regions), 'bams', len(mine), flush=True)
    out = regions.copy()
    lib = []
    for b in mine:
        name, counts, mapped, mapped_auto, dt = count_bam((b, regions))
        out[name] = counts
        lib.append(dict(bam=name, mapped_reads_idxstats=mapped, mapped_reads_autosomes=mapped_auto))
        print(time.strftime('%H:%M:%S', time.gmtime()), name, 'total in sample', counts.sum(), f'{dt:.0f}s', flush=True)
    out.to_csv(SCRATCH / f'region_counts_shard{shard}.tsv.gz', sep='\t', index=False)
    pd.DataFrame(lib).to_csv(SCRATCH / f'bam_libsizes_shard{shard}.tsv', sep='\t', index=False)
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'done', flush=True)


def merge(nshard=3):
    key = ['seqnames', 'start', 'end', 'table']
    parts = [pd.read_csv(SCRATCH / f'region_counts_shard{i}.tsv.gz', sep='\t') for i in range(nshard)]
    out = parts[0]
    for p in parts[1:]:
        assert (p[key].values == out[key].values).all()
        out = pd.concat([out, p.drop(columns=key)], axis=1)
    cols = key[:3] + ['table'] + sorted(c for c in out.columns if c not in key)
    out = out[cols]
    assert out.shape[1] == 4 + 30
    out.to_csv(OUT / 'region_counts.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'mtime': 0})
    lib = pd.concat([pd.read_csv(SCRATCH / f'bam_libsizes_shard{i}.tsv', sep='\t') for i in range(nshard)])
    lib.sort_values('bam').to_csv(OUT / 'bam_libsizes.tsv', sep='\t', index=False)
    print('merged', out.shape)


if __name__ == '__main__':
    if sys.argv[1] == 'merge':
        merge()
    else:
        main(int(sys.argv[1]), int(sys.argv[2]))
