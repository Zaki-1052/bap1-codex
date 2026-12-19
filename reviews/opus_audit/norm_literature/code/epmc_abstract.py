# research/reviews/opus_audit/norm_literature/code/epmc_abstract.py
# Fetch Europe PMC core records (abstract, DOI, OA status, PMCID) by DOI or PMID
# and save the JSON for each to an output directory. Prints a short summary.
import json, sys, datetime, os, urllib.parse, urllib.request
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
outdir = sys.argv[1]
os.makedirs(outdir, exist_ok=True)
print('# run', datetime.datetime.now(datetime.timezone.utc).isoformat())
for ident in sys.argv[2:]:
    q = f'DOI:"{ident}"' if ident.startswith("10.") else f"EXT_ID:{ident} AND SRC:MED"
    url = BASE + "?" + urllib.parse.urlencode({"query": q, "format": "json", "resultType": "core"})
    res = json.load(urllib.request.urlopen(url, timeout=60))["resultList"]["result"]
    if not res:
        print("NOT FOUND", ident); continue
    r = res[0]
    fn = os.path.join(outdir, ident.replace("/", "_") + ".json")
    json.dump(r, open(fn, "w"))
    print("=" * 80)
    print(r.get("pmid", ""), r.get("pmcid", ""), r.get("doi", ""), r.get("pubYear", ""),
          r.get("journalInfo", {}).get("journal", {}).get("title", r.get("bookOrReportDetails", {}).get("publisher", "")),
          "OA=" + str(r.get("isOpenAccess", "")))
    print(r.get("authorString", "")[:200])
    print("TITLE:", r.get("title", ""))
    print("ABSTRACT:", r.get("abstractText", "")[:3000])
