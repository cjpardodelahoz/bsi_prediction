import openpyxl, re, json, urllib.request, urllib.parse, time

# Check 1: is "Clostridium botulinum A" in the xlsx?
wb = openpyxl.load_workbook('document/manuscript/ncbi/mimag_biosample_metadata.xlsx')
ws = wb.active
header = [c.value for c in ws[12]]
org_col = header.index('*organism') + 1
names = set(ws.cell(r, org_col).value for r in range(13, ws.max_row + 1))

hit = [n for n in names if 'botulinum' in (n or '').lower()]
print("Names with botulinum:", hit)

# Check 2: any 3-word names ending in a lone uppercase letter (potential bare GTDB suffix)
suspect = [n for n in names if n and len(n.split()) == 3
           and re.match(r'^[A-Z]$', n.split()[-1])]
print("3-word names ending in single uppercase letter:", suspect[:30])

# Check 3: NCBI lookup
def ncbi_lookup(term):
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
           "?db=taxonomy&term=" + urllib.parse.quote('"' + term + '"[Scientific Name]') +
           "&retmode=json&retmax=1")
    with urllib.request.urlopen(url, timeout=10) as r:
        data = json.load(r)
    ids = data["esearchresult"]["idlist"]
    if not ids:
        return None, None
    taxid = ids[0]
    time.sleep(0.4)
    url2 = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            "?db=taxonomy&id=" + taxid + "&retmode=json")
    with urllib.request.urlopen(url2, timeout=10) as r:
        data2 = json.load(r)
    return taxid, data2["result"][taxid]["scientificname"]

for query in ["Clostridium botulinum A", "Clostridium botulinum"]:
    taxid, name = ncbi_lookup(query)
    print("Query: {:<35s}  taxid={}  name={!r}".format(repr(query), taxid, name))
    time.sleep(0.4)
