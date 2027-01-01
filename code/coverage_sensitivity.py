"""Sensitivity of the coverage audit to the functional-group vocabulary.
Adds 14 patterns to the 22 of chem.py and recomputes the share outside the F1001 battery."""
import sys, json, pandas as pd
sys.path.insert(0,'code'); import chem
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
EXTRA={
 "Aldehyde":"[CX3;H1,H2;!$(C-[N,O,S])]=[OX1]",
 "Acyl halide":"[CX3](=[OX1])[F,Cl,Br,I]",
 "Sulfonic acid or sulfonate":"[SX4](=O)(=O)([#6])[OX2,OX1-]",
 "Isocyanate":"[NX2]=C=[OX1]",
 "Phenol":"c[OX2H]",
 "Thiol":"[SX2H][#6]",
 "Primary amine":"[NX3;H2;!$(N-C=[O,S,N])][#6]",
 "Secondary amine":"[NX3;H1;!$(N-C=[O,S,N])]([#6])[#6]",
 "Peroxide":"[OX2][OX2]",
 "Acid anhydride":"[CX3](=O)[OX2][CX3](=O)",
 "Hydrazine":"[NX3][NX3]",
 "Aryl halide":"c[F,Cl,Br,I]",
 "Sulfoxide or sulfone":"[#6][SX3,SX4](=O)[#6]",
 "Aromatic nitrogen":"[nX2]",
}
EP={k:Chem.MolFromSmarts(v) for k,v in EXTRA.items()}
assert all(v is not None for v in EP.values())
def ext(m):
    g=set()
    for k,p in EP.items():
        try:
            if m.HasSubstructMatch(p): g.add(k)
        except Exception: pass
    return g
# unit checks: (smiles, must match, must not match)
TESTS=[("C=O",{"Aldehyde"},set()),("CC=O",{"Aldehyde"},set()),("CN(C)C=O",set(),{"Aldehyde"}),("OC=O",set(),{"Aldehyde"}),
 ("ClC(Cl)=O",{"Acyl halide"},{"Aldehyde"}),("OS(O)(=O)=O",set(),{"Sulfonic acid or sulfonate"}),
 ("OS(=O)(=O)C(F)(F)F",{"Sulfonic acid or sulfonate"},set()),("CN=C=O",{"Isocyanate"},set()),("Oc1ccccc1",{"Phenol"},set()),
 ("CO",set(),{"Phenol"}),("CS",{"Thiol"},set()),("CSC",set(),{"Thiol"}),("CN",{"Primary amine"},{"Secondary amine"}),
 ("CCNCC",{"Secondary amine"},{"Primary amine"}),("CC(N)=O",set(),{"Primary amine"}),("OO",{"Peroxide"},set()),
 ("CC(=O)OC(C)=O",{"Acid anhydride"},set()),("NN",{"Hydrazine"},set()),("Clc1ccccc1",{"Aryl halide"},set()),
 ("ClCCl",set(),{"Aryl halide"}),("CS(C)=O",{"Sulfoxide or sulfone"},set()),("c1ccncc1",{"Aromatic nitrogen"},set()),
 ("[O-][N+](=O)c1ccccc1",set(),{"Aromatic nitrogen","Aryl halide"})]
for smi,yes,no in TESTS:
    g=ext(Chem.MolFromSmiles(smi)); assert yes<=g and not (no&g),(smi,g)
PANEL=["67-64-1","75-05-8","75-15-0","75-09-2","109-89-7","141-78-6","110-54-3","67-56-1","1310-73-2","7664-93-9",
 "109-99-9","108-88-3","7664-41-7","7782-50-5","7647-01-0","106-99-0","68-12-2","75-21-8","74-87-3","98-95-3","127-18-4"]
A=chem.load_structures('data'); bel,bgr,bx=set(),set(),set()
for c in PANEL:
    m=chem.prepare(A[c],c); e,g=chem.feats(m); bel|=e; bgr|=g; bx|=ext(m)
def audit(cas_list):
    base=wide=0; add={}
    rows=[]
    for c in cas_list:
        m=chem.prepare(A.get(c),c)
        if m is None: continue
        e,g=chem.feats(m); x=ext(m)-bx
        b=bool(e-bel) or bool(g-bgr); w=b or bool(x)
        base+=b; wide+=w
        if not b and x:
            for k in x: add[k]=add.get(k,0)+1
        rows.append((c,b,w,";".join(sorted(x))))
    return base,wide,len(rows),add,rows
TP=json.load(open('data/tic_pfas.json'))
chart=pd.read_csv('data/scope423.csv').cas.tolist()
out={"battery_extra_groups":sorted(bx),"patterns":EXTRA}
for name,lst in [("chart",chart),("itf25",[c for c in TP["TIC_ITF25_HIGH"] if c not in PANEL]),("pfas",list(TP["PFAS"]))]:
    b,w,n,add,rows=audit(lst)
    out[name]={"n":n,"outside_22":b,"outside_36":w,"newly_outside_by_group":dict(sorted(add.items(),key=lambda t:-t[1]))}
    print(name,n,"22 patterns:",b,f"({b/n:.1%})","36 patterns:",w,f"({w/n:.1%})",out[name]["newly_outside_by_group"])
    if name=="itf25": print("  ",[(TP["TIC_ITF25_HIGH"][c],x) for c,b_,w_,x in rows if x])
print("battery carries of the 14:",sorted(bx))
json.dump(out,open('data/coverage_sensitivity.json','w'),indent=1)
