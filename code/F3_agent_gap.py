import json,re,matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8})
K={d['product']:d for d in json.load(open("data/kappler.json"))}
AGCAS={'505-60-2':'HD','107-44-8':'GB','541-25-3':'L','96-64-0':'GD','50782-69-9':'VX'}
EXCL=re.compile(r'mustard|sarin|lewisite|soman|tabun|^vx|chloroethyl|arsine|methanefluoro|diisopropylamino',re.I)
def fin(s):
    s=(s or '').strip()
    m=re.match(r'^(\d+(?:\.\d+)?)$',s)
    return float(m.group(1)) if m else None

fabs=["Z200","Z300","Z500"]
fig,(a1,a2)=plt.subplots(2,1,figsize=(7.2,7.4),gridspec_kw={'height_ratios':[1.25,1.0]})
fig.subplots_adjust(left=0.145,right=0.975,top=0.925,bottom=0.125,hspace=0.66)

import pandas as _pd
_KC=_pd.read_csv("data/kappler_clean.csv")
rng=np.random.default_rng(3)
_SHA={"Mustard (HD)":"HD","Lewisite (L)":"L","Sarin (GB)":"GB","VX":"VX","Soman (GD)":"GD"}
for i,p in enumerate(fabs):
    y=len(fabs)-1-i
    g=_KC[_KC.fabric==p]
    gi=g[g.is_agent==0]
    v=gi[gi.censor==0].t_min.tolist()
    cens=int((gi.censor==1).sum())
    a1.scatter(v,y+rng.normal(0,0.055,len(v)),s=11,color="#9fb8cc",edgecolor="none",zorder=2)
    a1.scatter([620]*cens,y+rng.normal(0,0.055,cens),s=11,color="#cfd8de",edgecolor="none",zorder=1)
    ga=g[g.is_agent==1]
    ag={_SHA.get(r.agent_name,r.agent_name):(None if r.censor==1 else float(r.t_min))
        for r in ga.itertuples()}
    for k,f in ag.items():
        if f is not None:
            a1.scatter([f],[y],s=115,marker="v",color="#b03030",edgecolor="black",lw=0.8,zorder=5)
            a1.annotate(k,(f,y),textcoords="offset points",xytext=(0,13),ha="center",
                        fontsize=8.5,fontweight="bold",color="#b03030")
        else:
            a1.scatter([620],[y],s=60,marker="v",color="#1d6b3f",edgecolor="black",lw=0.6,zorder=5)
    a1.text(1.15,y+0.30,f"{len(v)} finite / {cens} censored",fontsize=6.8,color="#666666")
a1.axvline(480,color="#888888",ls="--",lw=1)
a1.text(468,2.52,"480 min test limit",rotation=90,ha="right",va="top",fontsize=7,color="#666666")
a1.set_xscale("log"); a1.set_xlim(1,900)
a1.set_yticks(range(len(fabs))); a1.set_yticklabels(fabs[::-1],fontsize=9)
a1.set_xticks([1,10,100,480]); a1.set_xticklabels(["1","10","100","480"])
a1.set_xlabel("Normalised breakthrough time (min, ASTM F739)")
a1.set_ylim(-0.45,2.75)
a1.set_title("(a)  Industrial chemicals and warfare agents on the same fabric, in the same table",
             loc="left",fontsize=9.5,fontweight="bold",pad=10)
h=[plt.Line2D([],[],marker='o',ls='',ms=5,mfc="#9fb8cc",mec='none',label="industrial chemical, broke through"),
   plt.Line2D([],[],marker='o',ls='',ms=5,mfc="#cfd8de",mec='none',label="industrial chemical, no breakthrough"),
   plt.Line2D([],[],marker='v',ls='',ms=8,mfc="#b03030",mec='black',label="warfare agent that broke through"),
   plt.Line2D([],[],marker='v',ls='',ms=7,mfc="#1d6b3f",mec='black',label="warfare agent, no breakthrough")]
a1.legend(handles=h,fontsize=6.9,frameon=False,loc="upper center",ncol=2,bbox_to_anchor=(0.5,-0.185))
a1.grid(axis="x",alpha=0.25,lw=0.6)

# Panel b
import pandas as pd
KC=pd.read_csv("data/kappler_clean.csv")
ind=KC[KC.is_agent==0]
rate={f:g.censor.mean() for f,g in ind.groupby("fabric")}
nn_={f:len(g) for f,g in ind.groupby("fabric")}
AG=KC[KC.is_agent==1]
SHA={"Mustard (HD)":"HD","Lewisite (L)":"L","Sarin (GB)":"GB","VX":"VX","Soman (GD)":"GD"}
order=["HD","L","GB","VX","GD"]
x=np.arange(len(fabs))
PANEL=set("67-64-1 75-05-8 75-15-0 75-09-2 109-89-7 141-78-6 110-54-3 67-56-1 1310-73-2 7664-93-9 109-99-9 108-88-3 7664-41-7 7782-50-5 7647-01-0 106-99-0 68-12-2 75-21-8 74-87-3 98-95-3 127-18-4".split())
bat=ind[ind.cas.isin(PANEL)]
brate={f:g.censor.mean() for f,g in bat.groupby("fabric")}
bn={f:len(g) for f,g in bat.groupby("fabric")}
W=0.30
a2.bar(x-W/2-0.01,[brate[f] for f in fabs],W,color="#1d3f5e",edgecolor="black",lw=.6)
a2.bar(x+W/2+0.01,[rate[f] for f in fabs],W,color="#8fb1d0",edgecolor="black",lw=.6)
for i,f in enumerate(fabs):
    for xx,v,n,col in ((i-W/2-0.01,brate[f],bn[f],"white"),(i+W/2+0.01,rate[f],nn_[f],"black")):
        inside=v>0.2
        a2.text(xx,v-0.045 if inside else v+0.03,f"{v:.2f}",ha="center",
                va="top" if inside else "bottom",color=col if inside else "black",
                fontsize=7.4,fontweight="bold")
        a2.text(xx,-0.07,f"n={n}",ha="center",va="top",fontsize=6.4,color="#666")
ytop={"HD":1.84,"L":1.68,"GB":1.52,"VX":1.36,"GD":1.20}
for ag in order:
    a2.text(-0.72,ytop[ag],ag,ha="right",va="center",fontsize=7.6,fontweight="bold")
    for i,f in enumerate(fabs):
        r=AG[(AG.fabric==f)&(AG.agent_name.map(lambda v:SHA.get(v))==ag)]
        if r.empty:
            a2.text(i,ytop[ag],"–",ha="center",va="center",fontsize=8.5,color="#bbb"); continue
        held=int(r.censor.iloc[0])==1
        a2.scatter(i,ytop[ag],s=72,marker="o" if held else "X",
                   color="#2a6090" if held else "#b03030",
                   edgecolor="black",lw=.7,zorder=3)
a2.axhline(1.10,color="#e2e2e2",lw=.9)
a2.set_xticks(x); a2.set_xticklabels(fabs,fontsize=8.6,fontweight="bold")
a2.set_yticks([0,0.25,0.5,0.75]); a2.tick_params(labelsize=7.6)
a2.set_ylim(-0.17,2.00); a2.set_xlim(-1.15,len(fabs)-0.35)
a2.set_ylabel("Fraction of chemicals\nthat held",fontsize=7.8)
import matplotlib.patches as _mp
h2=[_mp.Patch(fc="#1d3f5e",ec="black",lw=.6,label="F1001 battery chemicals held"),
    _mp.Patch(fc="#8fb1d0",ec="black",lw=.6,label="all charted industrial chemicals held"),
    plt.Line2D([],[],marker="o",ls="",ms=6.5,mfc="#2a6090",mec="black",mew=.7,label="agent held"),
    plt.Line2D([],[],marker="X",ls="",ms=7.5,mfc="#b03030",mec="black",mew=.7,label="agent broke through"),
    plt.Line2D([],[],marker="$-$",ls="",ms=7,color="#bbb",label="not tested")]
a2.legend(handles=h2,fontsize=7.0,frameon=False,ncol=3,loc="upper center",
          bbox_to_anchor=(0.5,-0.135),handletextpad=0.3,columnspacing=1.6)
a2.set_title("(b)  Neither ranking orders agent outcomes",
             loc="left",fontsize=9.5,fontweight="bold",pad=24)
a2.text(0.0,1.045,"Z300 holds more battery and more charted chemicals than Z200, yet only Z300 breaks through on lewisite",
        transform=a2.transAxes,fontsize=7.4,color="#666",ha="left",va="bottom")
for sp in ("top","right"): a2.spines[sp].set_visible(False)
fig.savefig("F3_agent_gap.png",dpi=600,facecolor="white",transparent=False); print("ok")
