"""Independent check of every structure used in the audit.

For each CAS number the EPA CompTox Chemicals Dashboard record is fetched and
its molecular formula and structure are compared with the structure used
here: first on the element set, then on the set of matched functional groups.
Each chart name is also looked up by name and the CAS number returned is
compared with the CAS number printed in the chart.  Responses are cached in
data/comptox_cas_check.json and data/comptox_name_check.json; delete them to
query again.  Output: data/structure_check.csv.
"""
import json,re,sys,os,time,subprocess,urllib.parse,pandas as pd
sys.path.insert(0,'code')
from chem import prepare,feats,load_structures
from rdkit import Chem
B='https://comptox.epa.gov/dashboard-api/ccdapp1/search/chemical/equal-with-detail/'
def get(q):
    for t in range(4):
        p=subprocess.run(['curl','-s','-m','20',B+urllib.parse.quote(q)],capture_output=True,text=True).stdout
        try: return json.loads(p)
        except Exception: time.sleep(1+t)
    return None
def cached(path):
    return json.load(open(path)) if os.path.exists(path) else {}
def clean(n):
    n=re.sub(r'\([^)]*(%|°|mg|sat|soln|wt|liq|gas|molten|in )[^)]*\)','',n,flags=re.I)
    return re.sub(r'\s+\d+(\.\d+)?\s*%.*$','',n).strip(' ,')
A=load_structures()
perm=pd.read_csv('data/suitgate_permeation.csv')
pc='cas_printed' if 'cas_printed' in perm else 'cas'
cas=set(perm['cas'].dropna())|set(perm[pc].dropna())|set(pd.read_csv('data/kappler_clean.csv').cas)|set(A)
cas=sorted(c for c in map(str,cas) if re.match(r'^\d+-\d\d-\d$',c))
C=cached('data/comptox_cas_check.json')
for c in cas:
    if c not in C:
        j=get(c); C[c]=[{k:x.get(k) for k in('preferredName','molFormula','smiles','multicomponent')} for x in j] if j else None
        time.sleep(0.15)
json.dump(C,open('data/comptox_cas_check.json','w'))
inuse=set(map(str,perm['cas'].dropna()))|set(pd.read_csv('data/kappler_clean.csv').cas)|{k for k in A if k not in set(map(str,perm[pc].dropna()))}
rows=[]
for c in cas:
    v=C.get(c); s=A.get(c); m=prepare(s,c)
    if c not in inuse and m is not None: rows.append(dict(cas=c,check='printed CAS superseded, structure not used')); continue
    if not v: rows.append(dict(cas=c,check='no CompTox record')); continue
    ref=set(re.findall(r'[A-Z][a-z]?',v[0]['molFormula'] or ''))
    if m is None: rows.append(dict(cas=c,name=v[0]['preferredName'],check='no structure used')); continue
    e,g=feats(m); st='ok'
    if not ref: st='no reference formula'
    elif e-{'H'}!=ref-{'H'}: st='ELEMENT MISMATCH'
    else:
        r=prepare(v[0]['smiles'],c) if v[0]['smiles'] and '*' not in v[0]['smiles'] else None
        if r is not None and feats(r)[1]!=g: st='group set differs'
    rows.append(dict(cas=c,name=v[0]['preferredName'],formula=v[0]['molFormula'],used=s,check=st))
N=cached('data/comptox_name_check.json')
names=perm.dropna(subset=[pc]).drop_duplicates('chemical').set_index('chemical')[pc].to_dict()
for n,c in names.items():
    if not re.match(r'^\d+-\d\d-\d$',str(c)): continue
    if n not in N:
        j=get(clean(n)); N[n]={'cas':c,'q':clean(n),'hit':[(x.get('casrn'),x.get('preferredName')) for x in j][:3] if j else None}
        time.sleep(0.1)
json.dump(N,open('data/comptox_name_check.json','w'))
res=sum(1 for n in names if N.get(n,{}).get('hit'))
for n,c in names.items():
    v=N.get(n)
    if v and v['hit'] and c not in [h[0] for h in v['hit']]:
        rows.append(dict(cas=c,name=n,formula='',used='name resolves to '+v['hit'][0][0]+' ('+v['hit'][0][1]+')',check='NAME-CAS DIFFERS'))
d=pd.DataFrame(rows); d.to_csv('data/structure_check.csv',index=False)
print('CAS checked',len(cas),'| names',len(names),'resolved by name',res)
print(d.check.value_counts().to_string())
print(d[d.check.isin(['ELEMENT MISMATCH','group set differs'])][['cas','name','used']].to_string())
