# research/investigations/ub_composition/lab_trace/code/binarr.py
# helper: read a bigwig chromosome into a 50-bp bin array (float64); bins absent from file are NaN
import pyBigWig, numpy as np
BIN=50
def bins(bw, ch, length=None):
    if length is None: length=bw.chroms(ch)
    nb=(length+BIN-1)//BIN
    out=np.full(nb, np.nan)
    iv=bw.intervals(ch)
    if not iv: return out
    a=np.array(iv,dtype=np.float64)
    s=(a[:,0].astype(np.int64))//BIN; e=(a[:,1].astype(np.int64)-1)//BIN+1
    rep=e-s
    idx=np.repeat(s,rep)+ (np.arange(rep.sum())-np.repeat(np.cumsum(rep)-rep,rep))
    out[idx]=np.repeat(a[:,2],rep)
    return out
