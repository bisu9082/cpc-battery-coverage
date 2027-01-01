"""Unit checks for the 22 functional-group patterns of chem.py.

Each pattern is run on molecules that should match and on molecules that
should not.  The 14 further patterns are checked in coverage_sensitivity.py.
"""
import sys
sys.path.insert(0,'code')
from chem import FG, prepare, feats
T={ # pattern: (should match, should not match)
"Thioether":(["CSC","ClCCSCCCl"],["CS","CSSC","S=C=S","CCOP(C)(=O)SCCN(C(C)C)C(C)C"]),
"Thiocarbonyl":(["S=C=S"],["CSC","O=C=O","CC(C)=S"]),
"beta-haloalkyl":(["ClCCSCCCl","ClCCN(CCCl)CCCl"],["ClCCCl","ClCCO","CSC"]),
"Haloalkane":(["ClCCl","CCl","OC(=O)C(F)(F)F"],["ClC(Cl)=C(Cl)Cl","Clc1ccccc1","CC(Cl)=O"]),
"Haloalkene":(["ClC(Cl)=C(Cl)Cl","C=CCl","Cl/C=C/[As](Cl)Cl"],["ClCCl","Clc1ccccc1","C=CC"]),
"Phosphoryl":(["CC(C)OP(C)(F)=O","COP(=O)(OC)OC","CO[PH](=O)OC"],["ClP(Cl)Cl","CP(C)C","COP(OC)OC"]),
"P-F":(["CC(C)OP(C)(F)=O"],["CCOP(=O)(C#N)N(C)C","FC(F)F"]),
"P-S":(["CCOP(C)(=O)SCCN(C(C)C)C(C)C"],["CC(C)OP(C)(F)=O","CSC","COP(=S)(OC)OC"]),
"P-N":(["CCOP(=O)(C#N)N(C)C"],["CC(C)OP(C)(F)=O","CN(C)C"]),
"Organoarsenical":(["Cl/C=C/[As](Cl)Cl"],["[AsH3]","Cl[As](Cl)Cl"]),
"Nitrile":(["CC#N","C#N","C=CC#N"],["CN","CN=C=O","[C-]#[O+]"]),
"Tertiary amine":(["CCN(CC)CC","CN(C)c1ccccc1"],["CCNCC","CN","CN(C)C=O","CN(C)S(C)(=O)=O","c1ccncc1","Cn1cccc1"]),
"Alcohol":(["CO","OCCO"],["Oc1ccccc1","CC(O)=O","COC","O"]),
"Ketone":(["CC(C)=O","O=C1CCCCC1"],["CC=O","CC(O)=O","CC(=O)OC","CC(N)=O","CC(Cl)=O"]),
"Ester":(["CCOC(C)=O","COC(=O)OC"],["CC(O)=O","CC(C)=O","COC","CC(N)=O"]),
"Carboxylic acid":(["CC(O)=O","OC(=O)C(F)(F)C(F)(F)F"],["CCOC(C)=O","CC(=O)[O-].[Na+]","CC=O","CC(=O)OO"]),
"Ether":(["C1CCOC1","CCOCC","COc1ccccc1","C1CO1","CCOCCOC(C)=O"],["CCOC(C)=O","COC(=O)OC","CC(=O)OC(C)=O","CO","CC(O)=O"]),
"Aromatic ring":(["c1ccccc1","Cc1ccccc1","c1ccncc1"],["C1CCCCC1","C1=CCCCC1","c1ccoc1"]),
"Nitro":(["[O-][N+](=O)c1ccccc1","O=N(=O)c1ccccc1","C[N+](=O)[O-]"],["O[N+](=O)[O-]","CO[N+](=O)[O-]","CN","O=Nc1ccccc1"]),
"Amide":(["CN(C)C=O","CC(N)=O"],["CC(O)=O","CN(C)C","CC(C)=O"]),
"Epoxide":(["C1CO1","CC1CO1"],["C1CCOC1","C1CC1","CCOCC"]),
"Alkene":(["C=C","C=CC=C","ClC(Cl)=C(Cl)Cl"],["CC","c1ccccc1","CC=O","C#C"]),
}
assert set(T)=={n for n,_ in FG}, set(T)^{n for n,_ in FG}
bad=[]
for name,(yes,no) in T.items():
    for smi in yes:
        if name not in feats(prepare(smi,'x'))[1]: bad.append((name,smi,'should match'))
    for smi in no:
        if name in feats(prepare(smi,'x'))[1]: bad.append((name,smi,'should not match'))
for b in bad: print(b)
print(len(T),'patterns,',sum(len(a)+len(b) for a,b in T.values()),'checks,',len(bad),'failures')
assert not bad
