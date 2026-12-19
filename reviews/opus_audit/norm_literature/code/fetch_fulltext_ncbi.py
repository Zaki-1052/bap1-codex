# research/reviews/opus_audit/norm_literature/code/fetch_fulltext_ncbi.py
# Download PMC full-text JATS XML through NCBI E-utilities efetch (db=pmc),
# strip tags to plain text and save both. Reports whether a <body> element
# (i.e. full text, not just front matter) was returned. Unbuffered output.
# Replaces fetch_fulltext.py, whose Europe PMC endpoint returned 503s/timeouts.
import sys, os, re, time, datetime, urllib.request, html
outdir = sys.argv[1]
os.makedirs(outdir, exist_ok=True)
print("# run", datetime.datetime.now(datetime.timezone.utc).isoformat(), flush=True)
for pmcid in sys.argv[2:]:
    num = pmcid.replace("PMC", "")
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={num}&rettype=xml"
    try:
        xml = urllib.request.urlopen(url, timeout=60).read().decode("utf-8", "replace")
    except Exception as e:
        print(pmcid, "FAILED", type(e).__name__, str(e)[:120], flush=True); time.sleep(0.5); continue
    has_body = "<body" in xml
    open(os.path.join(outdir, pmcid + ".xml"), "w").write(xml)
    txt = html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml)))
    open(os.path.join(outdir, pmcid + ".txt"), "w").write(txt)
    print(pmcid, "OK", len(txt), "chars", "BODY" if has_body else "NO_BODY(front matter only)", flush=True)
    time.sleep(0.4)  # stay under NCBI's 3 requests/s without an API key
