# research/reviews/opus_audit/norm_literature/code/fill_citations.py
# Replace the free-text journal/volume/page part of each citation in
# references.tsv with values fetched from Europe PMC core records (by PMID),
# so no bibliographic detail is typed from memory. Rows without a PMID keep
# their citation (preprints, vendor and software documents).
import csv, json, sys, time, datetime, urllib.parse, urllib.request
path = sys.argv[1]
rows = list(csv.DictReader(open(path), delimiter="\t"))
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
print("# run", datetime.datetime.now(datetime.timezone.utc).isoformat())
for r in rows:
    pmid = r["pmid"].strip()
    if not pmid or pmid == "NA":
        continue
    url = BASE + "?" + urllib.parse.urlencode({"query": f"EXT_ID:{pmid} AND SRC:MED", "format": "json", "resultType": "core"})
    rec = json.load(urllib.request.urlopen(url, timeout=60))["resultList"]["result"][0]
    ji = rec.get("journalInfo", {})
    j = ji.get("journal", {}).get("isoabbreviation") or ji.get("journal", {}).get("title", "")
    vol, iss, pages = ji.get("volume", ""), ji.get("issue", ""), rec.get("pageInfo", "")
    yr = ji.get("yearOfPublication", rec.get("pubYear", ""))
    authors = rec.get("authorString", "")
    au = authors.split(", ")
    au_s = ", ".join(au[:3]) + (", et al." if len(au) > 3 else "")
    title = rec.get("title", "").rstrip(".")
    loc = f"{j} {vol}" + (f"({iss})" if iss else "") + (f":{pages}" if pages else "")
    r["citation"] = f"{au_s} {title}. {loc} ({yr})"
    r["year"] = str(yr)
    if rec.get("doi") and r["doi"].lower() != rec["doi"].lower():
        print("DOI mismatch", pmid, r["doi"], rec["doi"])
    print(pmid, "->", r["citation"][:160])
    time.sleep(0.2)
w = csv.DictWriter(open(path, "w"), fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
w.writeheader(); w.writerows(rows)
