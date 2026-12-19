# research/reviews/opus_audit/norm_literature/code/fetch_fulltext.py
# Download Europe PMC full-text XML for each PMCID (open-access subset and
# PMC author manuscripts where Europe PMC serves them), strip tags to plain
# text, and save both. Reports success/failure per PMCID; never fabricates.
import sys, os, re, datetime, urllib.request, html
outdir = sys.argv[1]
os.makedirs(outdir, exist_ok=True)
print("# run", datetime.datetime.now(datetime.timezone.utc).isoformat())
for pmcid in sys.argv[2:]:
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
    try:
        xml = urllib.request.urlopen(url, timeout=90).read().decode("utf-8", "replace")
    except Exception as e:
        print(pmcid, "FAILED", type(e).__name__, str(e)[:120]); continue
    open(os.path.join(outdir, pmcid + ".xml"), "w").write(xml)
    txt = re.sub(r"<[^>]+>", " ", xml)
    txt = html.unescape(re.sub(r"\s+", " ", txt))
    open(os.path.join(outdir, pmcid + ".txt"), "w").write(txt)
    print(pmcid, "OK", len(txt), "chars")
