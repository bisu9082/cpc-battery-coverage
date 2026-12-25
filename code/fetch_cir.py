import csv,json,os,time,urllib.request,urllib.parse
cp="data/smiles_cir.json"
cache=json.load(open(cp)) if os.path.exists(cp) else {}
cas=sorted({r['cas'] for r in csv.DictReader(open("data/kappler_clean.csv"))})
todo=[c for c in cas if c not in cache]
print("total",len(cas),"todo",len(todo),flush=True)
B="https://cactus.nci.nih.gov/chemical/structure/"
for i,c in enumerate(todo):
    smi=None
    for a in range(3):
        try:
            with urllib.request.urlopen(B+urllib.parse.quote(c)+"/smiles",timeout=20) as r:
                t=r.read().decode().strip()
            if t and "<" not in t and len(t)<300: smi=t.split("\n")[0].strip()
            break
        except Exception as e:
            if "404" in str(e): break
            time.sleep(1.0*(a+1))
    cache[c]=smi
    if i%25==0:
        json.dump(cache,open(cp,"w")); print(f"  {i}/{len(todo)}",flush=True)
    time.sleep(0.2)
json.dump(cache,open(cp,"w"))
print("resolved",sum(1 for v in cache.values() if v),"/",len(cache))
