import json,os,time,urllib.request,urllib.parse
PANEL_EN=[("Acetone","67-64-1"),("Acetonitrile","75-05-8"),("Carbon disulfide","75-15-0"),
 ("Dichloromethane","75-09-2"),("Diethylamine","109-89-7"),("Ethyl acetate","141-78-6"),
 ("n-Hexane","110-54-3"),("Methanol","67-56-1"),("Sodium hydroxide","1310-73-2"),
 ("Sulfuric acid","7664-93-9"),("Tetrahydrofuran","109-99-9"),("Toluene","108-88-3"),
 ("Ammonia","7664-41-7"),("Chlorine","7782-50-5"),("Hydrogen chloride","7647-01-0")]
EXTRA_F1001=[("1,3-Butadiene","106-99-0"),("Dimethylformamide","68-12-2"),
 ("Ethylene oxide","75-21-8"),("Methyl chloride","74-87-3"),("Nitrobenzene","98-95-3"),
 ("Tetrachloroethylene","127-18-4")]
AGENTS=[("Sulfur mustard HD","505-60-2"),("Nitrogen mustard HN-3","555-77-1"),
 ("Lewisite L","541-25-3"),("Tabun GA","77-81-6"),("Sarin GB","107-44-8"),
 ("Soman GD","96-64-0"),("Cyclosarin GF","329-99-7"),("VX","50782-69-9")]
cp="data/smiles_panel.json"
cache=json.load(open(cp)) if os.path.exists(cp) else {}
allc=PANEL_EN+EXTRA_F1001+AGENTS
B="https://cactus.nci.nih.gov/chemical/structure/"
for nm,cas in allc:
    if cas in cache: continue
    smi=None
    for a in range(3):
        try:
            with urllib.request.urlopen(B+urllib.parse.quote(cas)+"/smiles",timeout=20) as r:
                t=r.read().decode().strip()
            if t and "<" not in t and len(t)<300: smi=t.split("\n")[0].strip()
            break
        except Exception as e:
            if "404" in str(e): break
            time.sleep(1.2*(a+1))
    cache[cas]=smi; time.sleep(0.25)
json.dump(cache,open(cp,"w"))
print("resolved",sum(1 for nm,c in allc if cache.get(c)),"/",len(allc))
for nm,c in AGENTS: print(f"  {nm:24s} {c:12s} {cache.get(c)}")
