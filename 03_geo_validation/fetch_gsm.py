# -*- coding: utf-8 -*-
"""Fetch 52 GSM full records (metadata + expression table) for GSE151179."""
import urllib.request, ssl, json, os, time

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"
OUT = os.path.join(DATA, "gsm_full")
os.makedirs(OUT, exist_ok=True)
ctx = ssl.create_default_context(); ctx.check_hostname=False; ctx.verify_mode=ssl.CERT_NONE

def get(url, timeout=60, tries=15):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent":"Mozilla/5.0"})
            return urllib.request.urlopen(req, context=ctx, timeout=timeout).read().decode("utf-8","ignore")
        except Exception as e:
            time.sleep(2)
    raise RuntimeError(f"failed: {url}")

j = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=GSE151179%5BAccession%5D&retmode=json&retmax=100")
ids = [i for i in json.loads(j)["esearchresult"]["idlist"] if i.startswith("3")]
s = get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id={','.join(ids)}&retmode=json")
res = json.loads(s)["result"]
accs = sorted(res[i]["accession"] for i in ids)
print("total GSM:", len(accs), flush=True)

for k, acc in enumerate(accs):
    fp = os.path.join(OUT, acc + ".txt")
    if os.path.exists(fp) and os.path.getsize(fp) > 500000:
        continue
    txt = get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=full")
    if "series_matrix" in txt or "ID_REF" not in txt:
        print(acc, "BAD CONTENT", len(txt)); continue
    open(fp, "w").write(txt)
    print(f"{k+1}/{len(accs)} {acc} {len(txt)}B", flush=True)
    time.sleep(0.5)
print("ALL DONE")