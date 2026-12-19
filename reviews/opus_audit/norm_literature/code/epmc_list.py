# research/reviews/opus_audit/norm_literature/code/epmc_list.py
# Broader Europe PMC listing (more hits per query) for screening titles.
import json, sys, datetime, urllib.parse, urllib.request
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
n = int(sys.argv[1])
print('# run', datetime.datetime.now(datetime.timezone.utc).isoformat())
for q in sys.argv[2:]:
    url = BASE + "?" + urllib.parse.urlencode({"query": q, "format": "json", "resultType": "lite", "pageSize": n})
    res = json.load(urllib.request.urlopen(url, timeout=60))
    print("## Q:", q, "| hits:", res["hitCount"])
    for h in res["resultList"]["result"]:
        print("\t".join(str(h.get(k, "")) for k in ["pmid", "pmcid", "doi", "pubYear", "journalTitle", "title"])[:300])
