# investigations/polycomb/code/conway_read_comparison.py
"""Quantify missed and discordant mappings on two 5,000-pair subsets of the ESC data."""
from collections import Counter
import pysam
from conway_reads import BASE_DIR, TAB, hash_file, pd, write


def from_sam(path):
    pairs = {}
    with pysam.AlignmentFile(str(path), 'r') as src:
        for a in src:
            b = next(src)
            if a.is_read2:
                b, a = a, b
            assert a.is_read1 and b.is_read2
            assert a.query_name == b.query_name
            assert a.query_name not in pairs
            assert not any(r.is_secondary or r.is_supplementary for r in (a, b))
            proper = a.is_proper_pair and b.is_proper_pair
            if proper:
                assert a.reference_name == b.reference_name
            nt = 'both' if a.is_unmapped and b.is_unmapped else 'one' if a.is_unmapped or b.is_unmapped else 'neither'
            pairs[a.query_name] = dict(proper=proper, unmapped=nt, mq=min(a.mapping_quality,b.mapping_quality),
                 nm=sum(r.get_tag('NM') for r in (a,b)) if proper else -1,
                 locus=(a.reference_name, a.reference_start, b.reference_start, a.is_reverse, b.is_reverse) if proper else None)
    return pairs


def summarize():
    rows = []
    for path, run in [('pilot', 'SRR13204623'), ('pilot_second', 'SRR14552224')]:
        root = BASE_DIR/path
        for organism in ['mouse', 'fly']:
            v1 = root / (organism+'.sam')
            v2 = root / (organism+'.alt.sam')
            a, b = from_sam(v1), from_sam(v2)
            assert len(b) == 5000 and set(a).issubset(b)
            assert all(t['proper'] or t['unmapped'] == 'both' for t in a.values())
            ready = {k for k,x in a.items() if x['proper']}
            pair = {k for k,x in b.items() if x['proper']}
            high = {k for k in pair if b[k]['mq'] >= 30}
            both = high & ready
            agree = {k for k in both if a[k]['locus']==b[k]['locus']}
            alone = high - ready
            rows.append(dict(run=run, species=organism, total=len(b), v1=len(ready), v2=len(pair),
                     v2_HQ=len(high), shared_HQ=len(both), same_alignment_HQ=len(agree),
                     v2_HQ_only=len(alone), v2_HQ_only_nosub=sum(b[k]['nm']==0 for k in alone),
                     v2_HQ_only_suppressed=sum(k in a for k in alone), v1_only=len(ready - pair),
                     v1_has_not_HQ=len(ready - high),
                     v2_neither=sum(q['unmapped']=='both' for q in b.values()),
                     v2_one=sum(q['unmapped']=='one' for q in b.values()),
                     v2_discordant=sum(q['unmapped']=='neither' and not q['proper'] for q in b.values()),
                     v1_sam_sha=hash_file(v1),v2_sam_sha=hash_file(v2)))
            print(run,organism,'overall and v2-HQ-only total edit-distance counts',Counter(b[k]['nm'] for k in high),
                  Counter(b[k]['nm'] for k in alone),flush=True)
    frame = pd.DataFrame(rows)
    assert (frame.v2 + frame.v2_neither + frame.v2_one + frame.v2_discordant == frame.total).all()
    print(frame.drop(columns=['v1_sam_sha','v2_sam_sha']).to_string(index=False))
    write(frame,TAB/'conway_probe_alignments.tsv')


if __name__=='__main__':
    summarize()
