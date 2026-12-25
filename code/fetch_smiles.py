import csv,json,os,time,urllib.request,urllib.parse,sys
cache_path="data/smiles.json"
cache=json.load(open(cache_path)) if os.path.exists(cache_path) else {}
cas=sorted({r['cas'] for r in csv.DictReader(open("data/kappler_clean.csv"))})
todo=[c for c in cas if c not in cache]
print("total",len(cas),"cached",len(cache),"todo",len(todo))
B="https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
ok=fail=0
for i,c in enumerate(todo):
    got=None
    for attempt in range(4):
        try:
            u=B+urllib.parse.quote(c)+"/property/SMILES,MolecularWeight,XLogP,TPSA/JSON"
            with urllib.request.urlopen(u,timeout=25) as r:
                d=json.load(r)
            p=d["PropertyTable"]["Properties"][0]
            got={k:p.get(k) for k in ("SMILES","MolecularWeight","XLogP","TPSA")}
            break
        except Exception as e:
            msg=str(e)
            if "404" in msg: got=None; break
            time.sleep(1.5*(attempt+1))
    cache[c]=got
    ok+= got is not None; fail+= got is None
    if i%20==0:
        json.dump(cache,open(cache_path,"w")); print(f"  {i}/{len(todo)} ok={ok} fail={fail}",flush=True)
    time.sleep(0.35)
json.dump(cache,open(cache_path,"w"))
res=sum(1 for v in cache.values() if v and v.get("SMILES"))
print(f"DONE resolved {res}/{len(cache)}")
