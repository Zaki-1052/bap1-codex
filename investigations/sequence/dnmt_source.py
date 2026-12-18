# investigations/sequence/dnmt_source.py
"""Retrieve the flanking preferences cited by Adam et al. for the methyltransferases."""
import sources
import pandas as pd

if __name__=='__main__':
    sources.ARTICLES=['PMC7335073']
    sources.write(pd.DataFrame(list(sources.papers())),sources.TAB/'dnmt_tables.tsv')
