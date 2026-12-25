import re,sys,io,contextlib,numpy as np,pandas as pd
src=open('src/aft.py').read()
def run(pen,ad_fabric=True):
    s=src.replace("penalizer=0.12","penalizer=%g"%pen).replace('meta.to_csv("data/agent_predictions.csv",index=False)','')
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
    print("pen %.2f  C=%.3f  P(hold480) %.2f-%.2f  돌파쌍 %s  전부>0.5: %s"%(pen,g['ci'],m[col].min(),m[col].max(),[round(v,2) for v in bt],bool((m[col]>0.5).all())))
g,m=run(0.12); print("학습 사건수:",int(g['train'].E.sum()),"/",len(g['train']),"| 공변량:",[c for c in g['X'].columns if c not in('T','E')])
print("AD(직물 포함) thr %.2f 영역안 %d/12 :"%(g['thr'],m.in_AD.sum()),list(m[m.in_AD].agent))
g2,m2=run(0.12,False); print("AD(직물 제외) thr %.2f 영역안 %d/12 :"%(g2['thr'],m2.in_AD.sum()),list(m2[m2.in_AD].agent), [round(v,2) for v in m2.AD_dist])
