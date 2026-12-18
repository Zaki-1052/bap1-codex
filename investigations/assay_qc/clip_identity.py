# investigations/assay_qc/clip_identity.py
"""Summarize shared sequence beyond pUC19 matches without exporting reads."""
from common import *
from collections import Counter
import pysam

HERE=Path(__file__).resolve().parent
LEFT,RIGHT=237,309

def junctions(a,minclip=10):
    """BAM query_sequence is oriented to the matching reference."""
    clips={}
    if a.reference_start==LEFT and a.query_alignment_start>=minclip:
        clips["left"]=a.query_sequence[:a.query_alignment_start].upper()
    if a.reference_end==RIGHT and len(a.query_sequence)-a.query_alignment_end>=minclip:
        clips["right"]=a.query_sequence[a.query_alignment_end:].upper()
    return clips

def digest(seq):
    return hashlib.sha256(seq.encode()).hexdigest()

def support(root):
    rows=[]
    seen={"left":[],"right":[]}
    for p in sorted((root/"controls/bams").glob("*.bam")):
        sid=p.name.split(".")[0]
        with pysam.AlignmentFile(str(p),"rb") as b:
            for a in b:
                if a.reference_name=="pUC19":
                    for side,frag in junctions(a).items():
                        seen[side].append((sid,frag))
    for side,pp in seen.items():
        for k in [10,15,20,25,30,35,40]:
            terms=[(s,t[-k:] if side=="left" else t[:k]) for s,t in pp if len(t)>=k]
            seq,n=Counter(t for s,t in terms).most_common(1)[0]
            samples=set(s for s,t in terms if t==seq)
            rows.append(dict(side=side,k=k,sha256=digest(seq),n_consensus=n,n_long_enough=len(terms),
                             n_sequences=len(set(t for s,t in terms)),n_samples=len(samples),sample_ids=",".join(sorted(samples))))
    return pd.DataFrame(rows)

if __name__=="__main__":
    table=support(A)
    write(table,HERE/"clip_hashes.tsv")
    print(table[["side","k","n_consensus","n_long_enough","n_sequences","n_samples"]])
