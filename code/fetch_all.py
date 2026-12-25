import json,urllib.request,urllib.parse,time,pandas as pd,os
d=pd.read_csv('data/suitgate_permeation.csv')
have={}
for f in ['smiles_cir.json','smiles_panel.json']:
    try: have.update(json.load(open('data/'+f)))
    except: pass
out=dict(have)
todo=[c for c in sorted(set(d.cas.astype(str))) if c not in out]
print("todo",len(todo),flush=True)
for i,c in enumerate(todo):
    url="https://cactus.nci.nih.gov/chemical/structure/%s/smiles"%urllib.parse.quote(c)
    try:
        r=urllib.request.Request(url,headers={"User-Agent":"research-script/1.0"})
        s=urllib.request.urlopen(r,timeout=20).read().decode().strip()
        if s and "<" not in s and len(s)<400: out[c]=s
    except Exception: pass
    if i%40==0:
        print(i,len(out),flush=True); json.dump(out,open('data/smiles_all.json','w'))
    time.sleep(0.35)
json.dump(out,open('data/smiles_all.json','w'))
print("resolved",len(out),"of",len(set(d.cas.astype(str))),flush=True)
