# investigations/sequence/dnmt1_source.py
"""Retrieve DNMT1 controls for the substrate-preference analysis."""
import sources
import pandas as pd

if __name__=='__main__':
    sources.ARTICLES=['PMC7381644']
    sources.write(pd.DataFrame(list(sources.papers())),sources.TAB/'dnmt1_tables.tsv')
