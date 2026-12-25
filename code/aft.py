import csv,json,numpy as np,pandas as pd,warnings
warnings.filterwarnings("ignore")
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
RDLogger.DisableLog('rdApp.*')
from lifelines import WeibullAFTFitter
from lifelines.utils import concordance_index

smi=json.load(open("data/smiles_cir.json"))
rows=list(csv.DictReader(open("data/kappler_clean.csv")))

def desc(s):
    m=Chem.MolFromSmiles(s) if s else None
    if m is None: return None
    if '.' in s:
        # descriptors describe the permeating species: drop waters of
        # hydration and spectator counterions, keep the largest fragment
        fr=Chem.GetMolFrags(m,asMols=True,sanitizeFrags=False)
        fr=[f for f in fr if Chem.MolToSmiles(f) not in ('O','[OH2]')] or list(fr)
        m=max(fr,key=lambda x:x.GetNumHeavyAtoms())
        try: Chem.SanitizeMol(m)
        except Exception: return None
    hv=[a.GetSymbol() for a in m.GetAtoms()]
    return dict(MW=Descriptors.MolWt(m), LogP=Crippen.MolLogP(m), TPSA=rdMolDescriptors.CalcTPSA(m),
                HBD=rdMolDescriptors.CalcNumHBD(m), HBA=rdMolDescriptors.CalcNumHBA(m),
                RotB=rdMolDescriptors.CalcNumRotatableBonds(m), MR=Crippen.MolMR(m),
                Arom=rdMolDescriptors.CalcNumAromaticRings(m),
                FracCsp3=rdMolDescriptors.CalcFractionCSP3(m),
                nHalo=sum(1 for x in hv if x in ("F","Cl","Br","I")),
                nS=hv.count("S"), nN=hv.count("N"), nP=hv.count("P"), nAs=hv.count("As"),
                nHeavy=m.GetNumHeavyAtoms())
D={}
for c,s in smi.items():
    d=desc(s)
    if d: D[c]=d

data=[]
for r in rows:
    d=D.get(r['cas'])
    if not d: continue
    rec=dict(d); rec.update(fabric=r['fabric'], cas=r['cas'], chem=r['chemical'],
        is_agent=int(r['is_agent']), agent=r['agent_name'],
        T=float(r['t_min']), E=0 if int(r['censor'])==1 else 1)
    data.append(rec)
df=pd.DataFrame(data)
print("usable pairs:",len(df),"| agents:",int(df.is_agent.sum()),"| events(exact):",int(df.E.sum()))

FEAT=['MW','LogP','TPSA','HBD','HBA','RotB','MR','Arom','FracCsp3','nHalo','nS','nN','nP','nHeavy']
X=pd.get_dummies(df[FEAT+['fabric']],columns=['fabric'],drop_first=True).astype(float)
X['T']=df['T'].values; X['E']=df['E'].values
train=X[df.is_agent.values==0].copy()
test =X[df.is_agent.values==1].copy()
meta =df[df.is_agent.values==1][['fabric','agent','T','E','nAs','nS','nP']].reset_index(drop=True)

aft=WeibullAFTFitter(penalizer=0.12)
aft.fit(train,duration_col='T',event_col='E')
ci=concordance_index(train['T'],aft.predict_median(train),train['E'])
print(f"\ntrained on {len(train)} industrial pairs | in-sample concordance = {ci:.3f}")

pred=aft.predict_median(test).values
meta['pred_median_min']=np.round(pred,0)
meta['observed']=[f"{'>' if e==0 else ''}{t:.0f}" for t,e in zip(meta['T'],meta['E'])]

# applicability domain: kNN distance in standardised descriptor space
Z=X[[c for c in X.columns if c not in ('T','E')]].values
mu,sd=Z[df.is_agent.values==0].mean(0),Z[df.is_agent.values==0].std(0)+1e-9
Ztr=(Z[df.is_agent.values==0]-mu)/sd; Zte=(Z[df.is_agent.values==1]-mu)/sd
def knn(z,ref,k=5):
    d=np.sqrt(((ref-z)**2).sum(1)); return np.sort(d)[:k].mean()
dtr=np.array([knn(z,np.delete(Ztr,i,0)) for i,z in enumerate(Ztr)])
thr=np.quantile(dtr,0.95)
meta['AD_dist']=np.round([knn(z,Ztr) for z in Zte],2)
meta['in_AD']=meta['AD_dist']<=thr
print(f"AD threshold (95th pct of training kNN distance) = {thr:.2f}\n")
print(meta[['fabric','agent','observed','pred_median_min','AD_dist','in_AD','nAs']].to_string(index=False))
meta.to_csv("data/agent_predictions.csv",index=False)

# decision-relevant quantity: P(survive past 480 min)
import numpy as np
sf_te=aft.predict_survival_function(test,times=[480.0])
meta['P_hold_480']=np.round(sf_te.values[0],3)
sf_tr=aft.predict_survival_function(train,times=[480.0]).values[0]

print("\n-- descriptor coverage of the training set --")
tr_mask=df.is_agent.values==0
for col in ['nAs','nP','nS']:
    v=df[col].values[tr_mask]
    print(f"   {col:4s} training range {v.min()}-{v.max()}, non-zero in {int((v>0).sum())} of {int(tr_mask.sum())} pairs")
print(f"   lewisite nAs = {int(df[df.agent=='Lewisite (L)'].nAs.iloc[0])}  -> no training compound carries this element")

print("\n-- model decision vs reality on the 12 agent pairs --")
print(meta[['fabric','agent','observed','P_hold_480','AD_dist','in_AD']].to_string(index=False))
br=meta[meta.E==1]
print("\n-- the two pairs that actually broke through before 480 min --")
for _,r in br.iterrows():
    print(f"   {r['fabric']} / {r['agent']}: observed {int(r['T'])} min,"
          f" model P(hold 480 min) = {r['P_hold_480']:.2f}, flagged in-domain = {bool(r['in_AD'])}")
print(f"\n   mean P(hold) the model assigns to pairs that DID break through : {br['P_hold_480'].mean():.2f}")
print(f"   mean P(hold) the model assigns to pairs that held               : {meta[meta.E==0]['P_hold_480'].mean():.2f}")
json_out=meta.to_dict(orient='records')
import json as _j; _j.dump(json_out,open("data/agent_eval.json","w"),default=str)
