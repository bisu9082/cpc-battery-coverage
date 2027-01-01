import json,sys,pandas as pd,numpy as np,matplotlib;matplotlib.use("Agg")
sys.path.insert(0,"code")
import matplotlib.pyplot as plt, matplotlib.patches as mp
from collections import Counter
from chem import prepare, feats, load_structures
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8})
BLU,ORA,RED,GRY="#2a6090","#d98c2b","#b03030","#dcdcdc"
PANEL=["67-64-1","75-05-8","75-15-0","75-09-2","109-89-7","141-78-6","110-54-3","67-56-1",
 "1310-73-2","7664-93-9","109-99-9","108-88-3","7664-41-7","7782-50-5","7647-01-0",
 "106-99-0","68-12-2","75-21-8","74-87-3","98-95-3","127-18-4"]
A=load_structures(); TP=json.load(open('data/tic_pfas.json'))
bel,bgr=set(),set()
for c in PANEL:
    e,g=feats(prepare(A.get(c),c)); bel|=e; bgr|=g
AG={"505-60-2":"HD","555-77-1":"HN-3","541-25-3":"L","77-81-6":"GA","107-44-8":"GB",
    "96-64-0":"GD","329-99-7":"GF","50782-69-9":"VX"}
def run(d):
    rows=[]
    for c,n in d.items():
        m=prepare(A.get(c),c)
        if m is None: continue
        e,g=feats(m)
        rows.append(dict(name=n,el=" ".join(sorted(e-bel)),gr=";".join(sorted(g-bgr)),
                         me=len(e-bel),mg=len(g-bgr)))
    return pd.DataFrame(rows)
chart=pd.read_csv('data/scope423.csv').rename(columns={'miss_el':'me','miss_gr':'mg'})
PANEL_SET=set(PANEL)
tic=run({c:n for c,n in TP["TIC_ITF25_HIGH"].items() if c not in PANEL_SET})
pfas,ag=run(TP["PFAS"]),run(AG)
tic.to_csv('data/tic_audit.csv',index=False); pfas.to_csv('data/pfas_audit.csv',index=False)
sets=[("Manufacturer\ncharts",chart),("High-hazard\nTICs",tic),
      ("PFAS",pfas),("Warfare\nagents",ag)]
fig=plt.figure(figsize=(7.9,4.95))
gs=fig.add_gridspec(2,2,height_ratios=[0.52,1.0],hspace=0.95,wspace=0.40,
                    width_ratios=[1.05,1.2])
fig.subplots_adjust(left=0.105,right=0.985,top=0.915,bottom=0.215)
a0=fig.add_subplot(gs[0,:]); a1=fig.add_subplot(gs[1,0]); a2=fig.add_subplot(gs[1,1])
# --- panel (a): the two 21-chemical lists and their overlap
HI=TP["TIC_ITF25_HIGH"]; shared=[c for c in HI if c in PANEL_SET]
ns=len(shared)
for yi,(lab,tot,col) in enumerate(((f"ASTM F1001 battery",len(PANEL),"#6f9bc4"),
                                   (f"ITF-25 high hazard",len(HI),"#c98f5a"))):
    a0.barh(yi,ns,0.46,color="#444",edgecolor="black",lw=.6)
    a0.barh(yi,tot-ns,0.46,left=ns,color=col,edgecolor="black",lw=.6)
    a0.text(tot+0.35,yi,f"{tot}",va="center",fontsize=8,fontweight="bold")
a0.text(ns/2,1.55,f"{ns} shared",ha="center",va="bottom",fontsize=7.6,
        fontweight="bold",color="#222")
a0.plot([ns,ns],[-0.42,1.45],color="#222",lw=1.0,ls=":")
a0.set_yticks([0,1]); a0.set_yticklabels(["ASTM F1001\nbattery","ITF-25\nhigh hazard"],fontsize=7.2)
a0.set_xlim(0,24); a0.set_ylim(-0.6,1.95); a0.set_xticks([0,5,10,15,20])
a0.set_xlabel("Number of chemicals",fontsize=7.6,labelpad=1)
a0.tick_params(labelsize=7)
for sp in ("top","right","left"): a0.spines[sp].set_visible(False)
a0.set_title("(a)  Two 21-chemical lists, six chemicals in common",
             loc="left",fontsize=9.2,fontweight="bold",pad=6)
for i,(lab,r) in enumerate(sets):
    n=len(r)
    both=((r.me>0)&(r.mg>0)).sum()/n*100; el=((r.me>0)&(r.mg==0)).sum()/n*100
    gr=((r.me==0)&(r.mg>0)).sum()/n*100; cov=100-both-el-gr
    b=0
    for v,c in ((cov,GRY),(el,BLU),(gr,ORA),(both,RED)):
        a1.bar(i,v,0.60,bottom=b,color=c,edgecolor="black",lw=.6); b+=v
    a1.text(i,101.5,f"{100-cov:.0f}%",ha="center",va="bottom",fontsize=8.6,fontweight="bold")
a1.set_xticks(np.arange(len(sets)))
a1.set_xticklabels([f"{s[0]}\n(n = {len(s[1])})" for s in sets],fontsize=7.0,linespacing=1.35)
a1.set_ylabel("Share of substances (%)"); a1.set_ylim(0,112); a1.set_yticks([0,25,50,75,100])
a1.grid(axis="y",alpha=.25,lw=.6)
for s in ("top","right"): a1.spines[s].set_visible(False)
a1.set_title("(b)  Share falling outside the battery",loc="left",fontsize=9.2,fontweight="bold",pad=16)
h=[mp.Patch(fc=GRY,label="covered on both axes"),mp.Patch(fc=BLU,label="element absent"),
   mp.Patch(fc=ORA,label="group absent"),mp.Patch(fc=RED,label="both")]
a1.legend(handles=h,fontsize=6.6,frameon=False,ncol=2,loc="upper center",
          bbox_to_anchor=(0.5,-0.345),columnspacing=1.2,handlelength=1.3)
allr=pd.concat([r for _,r in sets],ignore_index=True)
ce=Counter(x for v in allr.el.fillna("") for x in str(v).split() if x)
cg=Counter(x for v in allr.gr.fillna("") for x in str(v).split(";") if x)
items=[(f"{k}  (element)",v,BLU) for k,v in ce.most_common(6)]+[(k,v,ORA) for k,v in cg.most_common(5)]
items.sort(key=lambda t:t[1]); y=np.arange(len(items))
a2.barh(y,[t[1] for t in items],0.66,color=[t[2] for t in items],edgecolor="black",lw=.6)
for i,t in enumerate(items): a2.text(t[1]+0.7,i,str(t[1]),va="center",fontsize=7.2,fontweight="bold")
a2.set_yticks(y); a2.set_yticklabels([t[0] for t in items],fontsize=7.2)
a2.set_xlabel("Substances carrying the feature (all sets)")
a2.set_xlim(0,max(t[1] for t in items)*1.20); a2.grid(axis="x",alpha=.25,lw=.6)
for s in ("top","right"): a2.spines[s].set_visible(False)
a2.set_title("(c)  What the battery does not contain",loc="left",fontsize=9.2,fontweight="bold",pad=16)
fig.savefig("F5_scope.png",dpi=600,facecolor="white",transparent=False)
for lab,r in sets:
    n=len(r); o=((r.me>0)|(r.mg>0)).sum()
    print(f"{lab.replace(chr(10),' '):32s} n={n:4d}  outside={o:4d} ({o/n:.0%})")
