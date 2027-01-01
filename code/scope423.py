import json,sys,pandas as pd; sys.path.insert(0,'code')
from chem import prepare,feats,load_structures
PANEL=["67-64-1","75-05-8","75-15-0","75-09-2","109-89-7","141-78-6","110-54-3","67-56-1",
 "1310-73-2","7664-93-9","109-99-9","108-88-3","7664-41-7","7782-50-5","7647-01-0",
 "106-99-0","68-12-2","75-21-8","74-87-3","98-95-3","127-18-4"]
A=load_structures()
bel,bgr=set(),set()
for c in PANEL:
    e,g=feats(prepare(A.get(c),c)); bel|=e; bgr|=g
cas=sorted({str(c) for c in pd.read_csv('data/suitgate_permeation.csv')['cas'].dropna().unique()})
rows=[]
for c in cas:
    if c in PANEL: continue
    m=prepare(A.get(c),c)
    if m is None: continue
    e,g=feats(m)
    rows.append(dict(cas=c,miss_el=len(e-bel),miss_gr=len(g-bgr),
                     el=" ".join(sorted(e-bel)),gr=";".join(sorted(g-bgr))))
r=pd.DataFrame(rows); r.to_csv('data/scope423.csv',index=False)
n=len(r); out=((r.miss_el>0)|(r.miss_gr>0)).sum()
print(f"charted chemicals {n}, outside the battery {out} ({out/n:.1%})")
print(f"  element only {((r.miss_el>0)&(r.miss_gr==0)).sum()}  group only {((r.miss_el==0)&(r.miss_gr>0)).sum()}  both {((r.miss_el>0)&(r.miss_gr>0)).sum()}")
