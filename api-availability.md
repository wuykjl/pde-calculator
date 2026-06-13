# API Availability of PDE-Related Databases

## Databases with Public APIs

### PubChem (PUG REST + PUG View) ✅ — Best for PDE
- **Type**: RESTful HTTP/JSON
- **Base**: `https://pubchem.ncbi.nlm.nih.gov/rest/pug/`
- **Docs**: https://pubchemdocs.ncbi.nlm.nih.gov/pug-rest
- **Rate limit**: No official limit; practical ~5 req/s
- **Key endpoints for PDE**:
  - Name→CID: `GET /pug/compound/name/{name}/cids/JSON`
  - CAS→CID: `GET /pug/compound/name/{cas}/cids/JSON`
  - Toxicity data: `GET /pug_view/data/compound/{cid}/JSON/?heading=Toxicity+Summary`
  - Full record: `GET /pug_view/data/compound/{cid}/JSON/`
- **Auth**: None required (public)
- **Reliability**: Very high; NCBI production service

### ECHA (European Chemicals Agency) ⚠️ — Partial
- **Type**: REST API via `/rest/api/`
- **Base**: `https://echa.europa.eu/rest/api/`
- **Docs**: https://echa.europa.eu/support/developer-api
- **Notes**: WAF blocks automated traffic from some IPs

### EPA CompTox Chemicals Dashboard ⚠️
- **Type**: REST API
- **Base**: `https://comptox.epa.gov/dashboard/api/`
- **Docs**: https://comptox.epa.gov/dashboard/api-reference
- **Key**: Free API key required

### WHO JECFA ⛔ — No public API
- Web interface only; data published as PDF monographs

## Databases WITHOUT Public APIs

| Database | Access method | Alternative |
|---|---|---|
| FDA IID | Web form only | Manual browser query |
| STEP (EuPFI) | Web interface | Manual browser |
| JPEC (日本) | Web interface (JP) | Manual browser |
| CDC/NIOSH | Web pages + bulk download | NIOSH Pocket Guide PDF |
| DrugFuture | Web form + CAS lookup | Curl with `?cas=XXX` |
| GESTIS/IFA | Web search | Curl with query params |
| 瑞欧佰药 PDE | Commercial | Paid service only |

## Recommended Fallback Chain

```
1. PubChem API (free, fast, public) ← PRIMARY
2. PubChem browser (if API fails)
3. ECHA API (if PubChem insufficient)
4. EPA CompTox (if RfD needed)
5. PubMed search (if animal study data missing)
```

## PubChem API Python Wrapper

```python
import json, urllib.request, sys

def pubchem_cid(name_or_cas):
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(name_or_cas)}/cids/JSON"
    req = urllib.request.Request(url, headers={"User-Agent": "HermesAgent/1.0"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        data = json.loads(resp.read())
    return data["IdentifierList"]["CID"][0]

def pubchem_toxicity_summary(cid):
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON/?heading=Toxicity+Summary"
    req = urllib.request.Request(url, headers={"User-Agent": "HermesAgent/1.0"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        data = json.loads(resp.read())
    rec = data.get("Record", {})
    texts = []
    def extract(s, depth=0):
        if depth>10: return
        if "Information" in s:
            for info in s["Information"]:
                if "Value" in info and "StringWithMarkup" in info["Value"]:
                    full = "".join(swm.get("String","") for swm in info["Value"]["StringWithMarkup"])
                    if len(full)>30: texts.append(full)
        for sub in s.get("Section",[]):
            extract(sub, depth+1)
    for section in rec.get("Section",[]):
        extract(section)
    return "\n".join(texts)
```
