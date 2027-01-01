import re,sys,io,contextlib,numpy as np,pandas as pd
src=open('code/aft.py').read()
def run(pen,ad_fabric=True):
    s=src.replace("penalizer=0.12","penalizer=%g"%pen).replace('meta.to_csv("data/agent_predictions.csv",index=False)','').replace('_j.dump(json_out,open("data/agent_eval.json","w"),default=str)','pass')   # a re-fit must not overwrite the primary outputs
    if not ad_fabric:
        s=s.replace("Z=X[[c for c in X.columns if c not in ('T','E')]].values","Z=X[[c for c in X.columns if c not in ('T','E') and not c.startswith('fabric')]].values")
    g={}
    with contextlib.redirect_stdout(io.StringIO()): exec(s,g)
    m=g['meta']; ph=[c for c in m.columns if 'hold' in c.lower() or c.startswith('P')]
    return g, m
for pen in (0.01,0.05,0.12,0.3,1.0):
    g,m=run(pen)
    col=[c for c in m.columns if 'P_hold' in c][0]
    bt=m[m.E==1][col]
    print("pen %.2f  C=%.3f  P(hold480) %.2f-%.2f  breakthrough pairs %s  all>0.5: %s"%(pen,g['ci'],m[col].min(),m[col].max(),[round(v,2) for v in bt],bool((m[col]>0.5).all())))
g,m=run(0.12); print("training events:",int(g['train'].E.sum()),"/",len(g['train']),"| covariates:",[c for c in g['X'].columns if c not in('T','E')])
print("AD (fabric included) thr %.2f inside %d/12 :"%(g['thr'],m.in_AD.sum()),list(m[m.in_AD].agent))
g2,m2=run(0.12,False); print("AD (fabric excluded) thr %.2f inside %d/12 :"%(g2['thr'],m2.in_AD.sum()),list(m2[m2.in_AD].agent), [round(v,2) for v in m2.AD_dist])
