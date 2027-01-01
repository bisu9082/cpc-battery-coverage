import json,numpy as np,warnings
warnings.filterwarnings("ignore")
from rdkit import Chem,RDLogger
from rdkit.Chem import Descriptors,Crippen,rdMolDescriptors
RDLogger.DisableLog('rdApp.*')
exec(open("code/coverage.py").read().split("cp=\"data/smiles_panel.json\"")[0])
cache=json.load(open("data/smiles_panel.json"))
def feats(s):
    m=Chem.MolFromSmiles(s)
    if m is None: return None,None
    fr=Chem.GetMolFrags(m,asMols=True)
    if len(fr)>1: m=max(fr,key=lambda x:x.GetNumHeavyAtoms())   # keep largest fragment (desalt)
    el=set(a.GetSymbol() for a in m.GetAtoms())
    v=[Descriptors.MolWt(m),Crippen.MolLogP(m),rdMolDescriptors.CalcTPSA(m),
       rdMolDescriptors.CalcNumHBD(m),rdMolDescriptors.CalcNumHBA(m),
       rdMolDescriptors.CalcNumRotatableBonds(m),Crippen.MolMR(m),
       m.GetNumHeavyAtoms(),rdMolDescriptors.CalcFractionCSP3(m)]
    return np.array(v,float),el

def build(lst):
    X=[];E=set();nm=[]
    for n,c in lst:
        v,el=feats(cache[c])
        if v is None: continue
        X.append(v);E|=el;nm.append(n)
    return np.array(X),E,nm

Xen,Een,_=build(PANEL_EN)
Xf,Ef,_=build(PANEL_EN+EXTRA_F1001)
Xa,Ea,nma=build(AGENTS)

print("=== element coverage ===")
print(f"EN ISO 6529 Annex A (15 chemicals): {sorted(Een)}")
print(f"ASTM F1001 battery  (21 chemicals): {sorted(Ef)}")
print(f"CWA set             ( 8 agents)   : {sorted(Ea)}")
print(f"\nelements in agents but ABSENT from EN panel   : {sorted(Ea-Een)}")
print(f"elements in agents but ABSENT from F1001 panel: {sorted(Ea-Ef)}")

print("\n=== per-agent element check ===")
for (n,c) in AGENTS:
    v,el=feats(cache[c])
    missEN=sorted(el-Een); missF=sorted(el-Ef)
    print(f"  {n:24s} elements={sorted(el)}  missing_from_F1001={missF if missF else '-'}")

mu,sd=Xf.mean(0),Xf.std(0)+1e-9
Zf=(Xf-mu)/sd; Za=(Xa-mu)/sd
print("\n=== descriptor-space distance from each agent to the ASTM F1001 panel ===")
# reference spread: pairwise NN distance within the panel
inner=[]
for i,z in enumerate(Zf):
    d=np.sqrt(((np.delete(Zf,i,0)-z)**2).sum(1)); inner.append(d.min())
thr=np.quantile(inner,0.95)
print(f"  within-panel nearest-neighbour distance: median {np.median(inner):.2f}, 95th pct {thr:.2f}\n")
rows=[]
for nm,z in zip(nma,Za):
    d=np.sqrt(((Zf-z)**2).sum(1)); rows.append((nm,d.min(),thr))
    print(f"  {nm:24s} nearest panel chemical distance = {d.min():.2f}   {'INSIDE' if d.min()<=thr else 'outside'}")
json.dump({"missing_elements_F1001":sorted(Ea-Ef),
           "agent_nn":{n:float(d) for n,d,_ in rows},"thr":float(thr)},
          open("data/coverage.json","w"),indent=1)
