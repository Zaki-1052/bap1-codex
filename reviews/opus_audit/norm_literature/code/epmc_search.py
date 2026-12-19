# research/reviews/opus_audit/norm_literature/code/epmc_search.py
# Query Europe PMC (public REST API) for candidate references and print
# PMID, PMCID, DOI, year, journal, open-access flag and title.
# Usage: python epmc_search.py "query1" "query2" ...
# Queries contain only public paper titles/authors/topics, never lab data.
import json, sys, urllib.parse, urllib.request, datetime

BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

def search(q, n=5):
    url = BASE + "?" + urllib.parse.urlencode(
        {"query": q, "format": "json", "resultType": "lite", "pageSize": n})
    with urllib.request.urlopen(url, timeout=60) as r:
        return json.load(r)["resultList"]["result"]

if __name__ == "__main__":
    print("# run", datetime.datetime.now(datetime.timezone.utc).isoformat())
    for q in sys.argv[1:]:
        print("## Q:", q)
        for h in search(q):
            print("\t".join(str(h.get(k, "")) for k in
                  ["pmid", "pmcid", "doi", "pubYear", "journalTitle", "isOpenAccess", "authorString", "title"])[:400])
