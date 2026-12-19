# research/reviews/audit_methylation/legacy_versions.py
"""Check the adult gene summary cache against the current and older source tables."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from gst_legacy_overlap import ROOT, DOWNSTREAM, PEAKS, TABLES, read_dmr


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    cache = pd.read_table(TABLES/'mecp2_gene_level_correlation.tsv')
    coord = pd.read_table(TABLES/'mecp2_coordinated_genes.tsv')
    cache_key = ['gene','chr','start','end']
    old = pd.read_table(DOWNSTREAM/'modality/old/DMR_Genes_CG/DMR_mc_control__mutant_20260121_172049.bed')
    old = old.rename(columns={'Chromosome':'chr','Start':'start','End':'end','Name':'gene'})
    old['chr'] = 'chr' + old.chr.astype(str)
    latest = read_dmr('mc')
    outputs = []
    keys = [['gene'],cache_key]
    for version, d in [('old_January',old),('run5_April',latest)]:
        for key in keys:
            x = d.sort_values('dmr_qvalue',kind='stable').drop_duplicates(key)
            a = cache.merge(x[key+['mod_difference','dmr_qvalue']],on=key,how='left',suffixes=('_cache','_source'),validate='many_to_one')
            error = (a.mod_difference_cache-a.mod_difference_source).abs()
            q = (a.dmr_qvalue_cache-a.dmr_qvalue_source).abs()
            # Significance-level p values can be machine floor, so use the
            # direct difference and both exact differences and comparison calls.
            outputs.append({'source':version,'key':','.join(key),'cached_rows':len(a),
                            'matched':a.mod_difference_source.notna().sum(),
                            'same_delta':(error<1e-11).sum(),
                            'same_q':(q<1e-14).sum(),
                            'same_q_call':((a.dmr_qvalue_cache<.05)==(a.dmr_qvalue_source<.05)).sum(),
                            'median_delta_error':error.median(),'max_delta_error':error.max()})
    out = pd.DataFrame(outputs)
    out.to_csv(args.output/'GST_cache_version_overlap.tsv',sep='\t',index=False)
    print(out.to_string(index=False))
    # Test whether all source rows had a valid annotated GST assignment.
    raw = pd.read_table(PEAKS/'MeCP2_annotated.txt')
    tested_symbols = set(raw.SYMBOL.dropna())
    expected = latest.sort_values('dmr_qvalue',kind='stable').drop_duplicates('gene')
    expected = expected[expected.gene.isin(tested_symbols)]
    print("Expected current §11 gene cache after peak annotation join",len(expected), "vs archived",len(cache))
    expected["recorded_in_cache"] = expected.gene.isin(cache.gene)
    expected.to_csv(args.output/'GST_gene_cache_missing.tsv.gz',sep='\t',index=False)
    print("Group DMR call by recorded or absent")
    print(pd.crosstab(expected.direction,expected.recorded_in_cache))
    # Check canonical gene membership. The original §11d export excludes genes
    # lacking adult assigned GST peaks. Downstream figures use it as if complete.
    mc = latest.sort_values('dmr_qvalue',kind='stable').drop_duplicates('gene')
    hm = read_dmr('hmc').sort_values('dmr_qvalue',kind='stable').drop_duplicates('gene')
    b = mc[['gene','chr','start','end','dmr_qvalue','mod_difference']].merge(hm[['gene','chr','start','end','dmr_qvalue','mod_difference']],on='gene',suffixes=('_mc','_hmc'),validate='one_to_one')
    b['coordinated'] = (b.dmr_qvalue_mc<.05)&(b.dmr_qvalue_hmc<.05)&(b.mod_difference_mc>0)&(b.mod_difference_hmc<0)
    b['recorded'] = b.gene.isin(coord.gene)
    b['adult_assigned_GST'] = b.gene.isin(tested_symbols)
    print("Canonical source table versus §11d handoff")
    print(pd.crosstab([b.coordinated,b.adult_assigned_GST],b.recorded))
    b.to_csv(args.output/'coord_definition_membership.tsv.gz',sep='\t',index=False)

    # §74 pairwise association of coordinated and nearest significant GST.
    # Compare three populations: original 23,150 with missing called negative;
    # all methylation-tested + GST-tested genes; same using complete DNA-only
    # coordinated classification from current DMR tables.
    from scipy.stats.contingency import odds_ratio
    from scipy.stats import fisher_exact
    m = pd.read_table(args.output/'GST_gene_classes.tsv.gz')
    m = m.merge(b[['gene','coordinated','recorded','adult_assigned_GST']],on='gene',how='left',validate='one_to_one')
    m['recorded'] = m.recorded.fillna(False).astype(bool)
    records = []
    for population, base, status, outcome in [
        ('legacy_master',m,'legacy_classes','recorded'),
        ('both_assays_original_GST_table',m[m.mecp2_nearest_fdr.notna() & m.coordinated.notna()],'nearest_from_legacy_population','recorded'),
        ('both_assays_all_GST_current',m[m.adult_assigned_GST.eq(True) & m.coordinated.notna()],'classes_nearest','coordinated'),
        ('both_assays_all_GST_any_up',m[m.adult_assigned_GST.eq(True) & m.coordinated.notna()],'classes_any','coordinated')
        ]:
        flags = base[status].eq('up_only')
        if status == 'classes_any':
            flags |= base[status].eq('both')
        o = base[outcome].astype(bool)
        a = np.asarray([[sum(flags&o),sum(flags&~o)],[sum(~flags&o),sum(~flags&~o)]])
        rr=odds_ratio(a);ci=rr.confidence_interval()
        records.append({'population':population,'GST_definition':status,'coord_definition':outcome,
                        'GST_up_coord':a[0,0],'GST_up_other':a[0,1],'GST_other_coord':a[1,0],'GST_other_other':a[1,1],
                        'OR':rr.statistic,'CI_low':ci.low,'CI_high':ci.high,'Fisher_p':fisher_exact(a).pvalue})
    out=pd.DataFrame(records)
    out.to_csv(args.output/'coordinated_GST_enrichment_revisions.tsv',sep='\t',index=False)
    print(out.to_string(index=False))


if __name__=='__main__':
    main()
