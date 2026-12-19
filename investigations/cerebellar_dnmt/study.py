# investigations/cerebellar_dnmt/study.py
"""Frozen definitions and common summaries for the Gabel cerebellar samples."""
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from common import R, W, AUTO, read, write, hash_file

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
SCRATCH=Path(os.environ['TMPDIR'])
DIRECTION=R/'investigations/direction'
UP=DIRECTION/'results'
FROZEN=W/'retained/direction'
GROUPS=['all','gain','stable','loss','gain_KR','gain_Aclow','gain_neither_noac','loss_Aclow']
CONTRASTS=[('gain','stable'),('gain','loss'),('gain_KR','stable'),('gain_Aclow','stable'),
           ('gain_KR','gain_Aclow'),('gain_KR','gain_neither_noac'),('gain_Aclow','gain_neither_noac'),
           ('gain_Aclow','loss_Aclow')]
LIBS=['flox1','flox2','deletion1','deletion2','WT_cerebellum']
SCREENS=['11','12','21','22']
COEFS=['offset','A','B','TM','D1','A21','TM21']
T95=t.ppf(.975,18)


def score_table():
    tab=read(OUT/'scores.tsv.gz')
    assert tab.code.tolist()==list(range(4096))
    delta=tab[COEFS[1:5]].to_numpy()
    comp=tab.comp.to_numpy()
    np.testing.assert_allclose(delta[comp],-delta,atol=1.e-12)
    return delta,comp


def data():
    info=read(OUT/'derived.tsv')
    assert info.chrom.tolist()==AUTO
    for row in info.itertuples():
        file=SCRATCH/(row.chrom+'.npz')
        assert hash_file(file)==row.sha256
        with np.load(file) as z:
            yield row.chrom,dict(z)


def groups(d):
    for j,g in enumerate(GROUPS):
        for k,screen in enumerate(SCREENS):
            yield g,screen,(d['tags'][:,k] & (1<<j))>0


def summary(values):
    """Equal weight to all four screens, same chromosome omitted together throughout."""
    assert values.shape[:2]==(4,20) and np.isfinite(values).all()
    result=values.mean(axis=0)
    est=result[0]
    se=np.sqrt(18/19*((result[1:]-result[1:].mean(axis=0))**2).sum(axis=0))
    return dict(value=est,lo=est-T95*se,hi=est+T95*se,se=se,
                screen_min=values[:,0].min(axis=0),screen_max=values[:,0].max(axis=0))


def omissions(a):
    assert a.shape[0]==19
    whole=a.sum(axis=0,keepdims=True)
    return np.concatenate([whole,whole-a],axis=0)


def rates(z):
    m,n=z[...,0],z[...,1]
    return np.divide(100.*m,n,out=np.full(n.shape,np.nan),where=n>0)
