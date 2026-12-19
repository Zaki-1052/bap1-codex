# research/reviews/opus_audit/norm_literature/code/fix_references.py
# Post-review corrections to references.tsv: unescape HTML entities, write
# without CSV quote doubling, and update claim/evidence fields that the
# advisor review found inaccurate or unlogged. Prints each change.
import csv, html, sys, datetime
p = sys.argv[1]
rows = list(csv.DictReader(open(p), delimiter="\t"))
print("# run", datetime.datetime.now(datetime.timezone.utc).isoformat())
upd = {
 "Fursova2021": {"claim_used_in_review": "cChIP-seq: HEK293T or S2 cells mixed with ESCs, matched inputs (10% of each ChIP); cnRNA-seq: genomic DNA aliquot to quantitate spike-in mixing; H2AK119ub1 gain largely uniform, ~1.5- to twofold",
                 "evidence_log": "logs/claims_lab_esc.log; logs/claims_extra.log; logs/claims_skene2017_fursova_context.log"},
 "Skene2017": {"claim_used_in_review": "1 ng Drosophila DNA added after the cleavage reaction; spike-normalized cleavage events proportional to starting cell number",
               "evidence_log": "logs/claims_cutrun.log; logs/claims_skene2017_fursova_context.log"},
 "Ambani2026": {"citation": "Ambani K, Ahn A, Watt AC, Blyth C, Russ B, Taylor M, Goel S, Oshlack A. Benchmarking normalisation methods for differential binding analysis in CUT&RUN. bioRxiv (v1 and v2)",
                "opened_via": "bioRxiv v1 and v2 HTML via curl, tags stripped, grepped",
                "claim_used_in_review": "CTCF/BRG1/ER CUT&RUN; v1: library size or background most robust, spike-in least reliable; v2: data-driven methods as implemented in DiffBind most robust, spike-in variable and to be justified with orthogonal assays; 20,000 S2 cells per reaction; 15 kb background bins",
                "evidence_log": "logs/claims_ambani.log; logs/claims_ambani_v2.log; logs/epmc_abstracts_recent.log"},
 "ChIPseqSpikeInFree_README": {"opened_via": "curl raw README (raw.githubusercontent.com/stjude/ChIPseqSpikeInFree/master/README.md), grepped",
                               "evidence_log": "logs/web_sources_grep.log"},
 "EpiCypher_support": {"opened_via": "curl page, tags stripped, grepped", "evidence_log": "logs/web_sources_grep.log"},
 "CST_blog": {"citation": "Cell Signaling Technology blog. Reliable Data Normalization for CUT&RUN and CUT&Tag with Whole Workflow Spike-In Controls (undated; fetched 2026-12-19)",
              "opened_via": "curl page, tags stripped, grepped",
              "claim_used_in_review": "Drosophila nuclei at the very beginning; 'yeast and E. coli DNA can't correct for differences in starting cell number or early handling steps'; carry-over E. coli 'cannot correct for differences in cell input or early wash steps' and 'varies from lot to lot'",
              "evidence_log": "logs/web_sources_grep.log"},
 "SNAP_CUTANA_guide": {"claim_used_in_review": "added just before primary antibody, scaled to cell number; K-MetStat = 16 nucleosomes (15 methyl states + unmodified); section 6.5 normalization example; text search for 'ubiq' and 'H2AK119' returned 0 matches"},
 "EpiCypher_Ecoli_TDS": {"claim_used_in_review": "digested and purified E. coli DNA, 0.5-1 ng added to the stop buffer; aim ~1% of reads; EpiCypher pAG-MNase has very low E. coli carryover; pure enzyme preps need post hoc spike"},
}
for r in rows:
    for k in ("citation", "claim_used_in_review"):
        r[k] = html.unescape(r[k])
    if r["id"] in upd:
        for k, v in upd[r["id"]].items():
            print(r["id"], k, "->", v[:100]); r[k] = v
for r in rows:
    for k, v in r.items():
        assert "\t" not in v and "\n" not in v, (r["id"], k)
w = csv.DictWriter(open(p, "w"), fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n",
                   quoting=csv.QUOTE_NONE, quotechar=None, escapechar=None)
w.writeheader(); w.writerows(rows)
print("rows", len(rows))
