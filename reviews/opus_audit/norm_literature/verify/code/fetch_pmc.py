# research/reviews/opus_audit/norm_literature/verify/code/fetch_pmc.py
# Independent re-fetch of cited full texts (PMC JATS XML via NCBI E-utilities efetch)
# and their bibliographic metadata (Crossref by DOI, Europe PMC by PMID).
# Usage: python -I fetch_pmc.py OUTDIR ID:PMCID:DOI:PMID [...]
# Writes OUTDIR/<ID>.xml, OUTDIR/<ID>.crossref.json, OUTDIR/<ID>.epmc.json
import json
import sys
import time
import urllib.request

UA = {"User-Agent": "literature-verifier/0.1 (research audit; generic client)"}


def get(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()


def main():
    outdir = sys.argv[1]
    for spec in sys.argv[2:]:
        sid, pmcid, doi, pmid = spec.split(":", 3)
        if pmcid != "NA":
            url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&retmode=xml&id="
                   + pmcid.replace("PMC", ""))
            data = get(url)
            open(f"{outdir}/{sid}.xml", "wb").write(data)
            print(f"{sid}\tpmc\t{pmcid}\t{len(data)} bytes", flush=True)
            time.sleep(0.5)
        if doi != "NA":
            data = get("https://api.crossref.org/works/" + doi)
            open(f"{outdir}/{sid}.crossref.json", "wb").write(data)
            m = json.loads(data)["message"]
            yr = (m.get("published-print") or m.get("published-online") or m.get("issued"))["date-parts"][0][0]
            print(f"{sid}\tcrossref\t{doi}\t{m.get('title',[''])[0][:90]}\t{(m.get('container-title') or [''])[0]}\t{yr}", flush=True)
            time.sleep(0.5)
        if pmid != "NA":
            data = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&query=EXT_ID:" + pmid + "%20AND%20SRC:MED")
            open(f"{outdir}/{sid}.epmc.json", "wb").write(data)
            res = json.loads(data)["resultList"]["result"]
            if res:
                r = res[0]
                print(f"{sid}\tepmc\t{pmid}\t{r.get('doi')}\t{r.get('pubYear')}\t{r.get('journalTitle')}\t{r.get('pmcid')}", flush=True)
            else:
                print(f"{sid}\tepmc\t{pmid}\tNO RESULT", flush=True)
            time.sleep(0.5)


if __name__ == "__main__":
    main()
