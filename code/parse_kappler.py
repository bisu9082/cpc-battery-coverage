from bs4 import BeautifulSoup
import re,json,os
AGENTS={'505-60-2':'Mustard (HD)','107-44-8':'Sarin (GB)','541-25-3':'Lewisite (L)',
        '96-64-0':'Soman (GD)','77-81-6':'Tabun (GA)','50782-69-9':'VX'}
out=[]
for f in sorted(os.listdir("agent")):
    if not (f.startswith("k_") and f.endswith(".html")): continue
    prod=f[2:-5].upper()
    so=BeautifulSoup(open("agent/"+f,encoding='utf-8',errors='ignore').read(),"lxml")
    rows=[]
    for tb in so.find_all("table"):
        for tr in tb.find_all("tr"):
            c=[x.get_text(" ",strip=True) for x in tr.find_all(["td","th"])]
            if len(c)>=3 and re.match(r'^\d{2,7}-\d{2,3}-\d$',c[1] or ''):
                rows.append({'chemical':c[0],'cas':c[1],'result':c[2]})
            elif len(c)>=3 and c[1].strip().lower() in ('mixture','n/a',''):
                rows.append({'chemical':c[0],'cas':c[1],'result':c[2]})
    if not rows: continue
    agents=[r for r in rows if r['cas'] in AGENTS or re.search(r'mustard|sarin|lewisite|soman|tabun|^vx',r['chemical'],re.I)]
    out.append({'product':prod,'n_rows':len(rows),'n_agents':len(agents),'rows':rows,'agents':agents})
    print(f"{prod:8s} rows={len(rows):4d}  agents={len(agents)}")
    for a in agents: print(f"          {a['chemical']:32s} {a['cas']:12s} {a['result']}")
json.dump(out,open("data/kappler.json","w"),ensure_ascii=False)
print("\ntotal rows:",sum(x['n_rows'] for x in out))
