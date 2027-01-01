"""Audit of the eight agents against the ASTM F1001 battery (Table 1, Fig. 1).

Writes data/fgroups.json (elements and functional groups of the battery and of
each agent) and data/table1.csv.  Elements and groups come from the shared
rule in chem.py; the nearest-neighbour distance is read from
data/coverage.json, written by coverage2.py.
"""
import json,csv,sys
sys.path.insert(0,'code')
from chem import prepare,feats,load_structures
exec(open("code/coverage.py").read().split("cp=\"data/smiles_panel.json\"")[0])   # PANEL_EN, EXTRA_F1001, AGENTS
A=load_structures()
BATTERY=[c for _,c in PANEL_EN+EXTRA_F1001]; assert len(BATTERY)==21
pe=set(); pg=set()
for c in BATTERY:
    e,g=feats(prepare(A[c],c)); pe|=e; pg|=g
ORDER=['C','H','Cl','N','O','F','P','S','As','Na']
def fmt(es): return ' '.join(sorted(es,key=lambda x:ORDER.index(x) if x in ORDER else 99))
SHORT={"Sulfur mustard HD":"Sulfur mustard (HD)","Nitrogen mustard HN-3":"Nitrogen mustard (HN-3)","Lewisite L":"Lewisite (L)",
       "Tabun GA":"Tabun (GA)","Sarin GB":"Sarin (GB)","Soman GD":"Soman (GD)","Cyclosarin GF":"Cyclosarin (GF)","VX":"VX"}
nn=json.load(open('data/coverage.json'))['agent_nn']
rows=[]; tab=[]
for name,c in AGENTS:
    e,g=feats(prepare(A[c],c))
    rows.append(dict(agent=name,cas=c,elements=sorted(e),groups=sorted(g),missing_elements=sorted(e-pe),missing_groups=sorted(g-pg)))
    tab.append([SHORT[name],fmt(e),fmt(e-pe) or 'none',len(g&pg),len(g-pg),round(nn[name],2)])
json.dump({"panel_elements":sorted(pe),"panel_groups":sorted(pg),"agents":rows},open("data/fgroups.json","w"),indent=1)
with open('data/table1.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(["Substance","Elements","Absent","Gcov","Gunc","Dist"]); w.writerows(tab)
print('battery elements',fmt(pe),'| groups',len(pg),sorted(pg))
for t in tab: print(t)
