# investigations/nanopore/methods_sources.py
"""Official source snapshots for provenance and the public aggregate control tallies. No outside code is run."""
from fetch import get,urls,TAB,write,pd
ORIGIN='https://raw.githubusercontent.com/'
AUTHOR='DominicOH/Analysis-of-nanopore-epigenetic-sequencing/e839c8e9f58eb5de98775be7a8f58937332db0aa/'
AUTHOR_FILES=['README.md','data/README.md','AnalysisTools/read_modbed.py','AnalysisTools/bin_gc.py',
              'fig1_methylation_standards.py','fig2_benchmark_modification_comparison.py',
              'figs1_coverage_comparison.py','table_s2_methlyation_statistics.py']
AUTHOR_FILES += [f'data/gc/controls/zymo_wga_unmodified_rep{i}.sorted.bedMethyl.percentGC.bed.gcBinned' for i in [1,2]]
AUTHOR_FILES += [f'data/depth_analysis/nanopore/CBM_{m}_rep{i}.masked.coverage' for m in [2,3] for i in [1,2]]


if __name__=='__main__':
    for item in AUTHOR_FILES:
        get(ORIGIN+AUTHOR+item,'publication_'+item.replace('/','_')+'.txt')
    for version in ['v0.2.4','v0.2.8-rc1']:
        for item in ['README.md','book/src/filtering.md']:
            get(ORIGIN+f'nanoporetech/modkit/{version}/'+item,'modkit_'+version+'_'+item.replace('/','_')+'.txt')
    write(pd.DataFrame(urls),TAB/'source_files.tsv')
