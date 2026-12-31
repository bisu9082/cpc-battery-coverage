import json,matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, matplotlib.patches as mp
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8})
BLU,RED,GRY="#2a6090","#b03030","#f5f5f5"

D=json.load(open("data/fgroups.json")); panel=set(D["panel_groups"])
cov_j=json.load(open("data/coverage.json"))
short=["HD","HN-3","L","GA","GB","GD","GF","VX"]
els=["C","H","N","O","S","Cl","F","P","As"]
inp={"C":1,"H":1,"N":1,"O":1,"S":1,"Cl":1,"F":0,"P":0,"As":0}
agel={"HD":{"C","Cl","S"},"HN-3":{"C","Cl","N"},"L":{"As","C","Cl"},
      "GA":{"C","N","O","P"},"GB":{"C","F","O","P"},"GD":{"C","F","O","P"},
      "GF":{"C","F","O","P"},"VX":{"C","N","O","P","S"}}
SH={"Sulfur mustard HD":"HD","Nitrogen mustard HN-3":"HN-3","Lewisite L":"L",
    "Tabun GA":"GA","Sarin GB":"GB","Soman GD":"GD","Cyclosarin GF":"GF","VX":"VX"}
agel={k:v|{"H"} for k,v in agel.items()}
gmap={SH[a["agent"]]:set(a["groups"]) for a in D["agents"]}
cols=["Haloalkane","Haloalkene","Alkene","Nitrile","Thioether",
      "beta-haloalkyl","Tertiary amine","Phosphoryl","P-F",
      "P-S","P-N","Organoarsenical"]
LBL={"Thioether":"Thio-\nether","beta-haloalkyl":"β-halo-\nalkyl",
 "Haloalkane":"Halo-\nalkane","Haloalkene":"Halo-\nalkene",
 "Organoarsenical":"Organo-\narsenical","Phosphoryl":"Phos-\nphoryl",
 "P-F":"P-F","P-S":"P-S","P-N":"P-N","Nitrile":"Nitrile",
 "Tertiary amine":"3°\namine","Alkene":"Alkene"}

fig=plt.figure(figsize=(7.9,6.9))
gs=fig.add_gridspec(2,2,height_ratios=[1.0,0.70],width_ratios=[8,11],
                    hspace=0.72,wspace=0.30)
fig.subplots_adjust(left=0.085,right=0.985,top=0.900,bottom=0.080)
a1=fig.add_subplot(gs[0,0]); a2=fig.add_subplot(gs[0,1]); a3=fig.add_subplot(gs[1,0]); a4=fig.add_subplot(gs[1,1])
n=8

def grid(ax,colnames,member,present,showy,xlab,fs):
    for i,s in enumerate(short):
        y=n-1-i
        for j,c in enumerate(colnames):
            if not present(s,c):
                ax.add_patch(mp.Rectangle((j,y),1,1,fc="white",ec="#d4d4d4",lw=0.6)); continue
            ax.add_patch(mp.Rectangle((j,y),1,1,fc=BLU if member(c) else RED,ec="white",lw=1.4))
    ax.set_xlim(0,len(colnames)); ax.set_ylim(0,n)
    ax.set_xticks([j+.5 for j in range(len(colnames))])
    ax.set_xticklabels(xlab,fontsize=fs,linespacing=1.25)
    ax.set_yticks([n-.5-i for i in range(n)])
    ax.set_yticklabels(short if showy else ["" ]*n,fontsize=8.6,fontweight="bold")
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.tick_params(length=0)

grid(a1,els,lambda e:inp[e],lambda s,e:e in agel[s],True,els,8.2)
for i,s in enumerate(short):
    for j,e in enumerate(els):
        if e in agel[s]:
            a1.text(j+.5,n-1-i+.5,e,ha="center",va="center",color="white",
                    fontsize=7.2,fontweight="bold")
grid(a2,cols,lambda c:c in panel,lambda s,c:c in gmap[s],False,
     [LBL[c] for c in cols],5.8)

for ax,ttl in ((a1,"(a)  Elements"),(a2,"(b)  Functional groups")):
    ax.set_title(ttl,loc="left",fontsize=9.3,fontweight="bold",pad=26)
for ax,colnames in ((a1,els),(a2,cols)):
    first=min(j for j,c in enumerate(colnames)
              if (c not in panel if colnames is cols else not inp[c]))
    a=first+0.04; b=len(colnames)-0.04
    ax.plot([a,b],[n+0.40,n+0.40],color=RED,lw=2.0,clip_on=False,solid_capstyle="butt")
    for xx in (a,b): ax.plot([xx,xx],[n+0.40,n+0.18],color=RED,lw=2.0,clip_on=False)
    ax.text((first+len(colnames))/2,n+0.60,"absent from the battery",ha="center",
            fontsize=7.0,color=RED,fontweight="bold")

h=[mp.Patch(fc=BLU,label="present in agent, and in the 21-chemical battery"),
   mp.Patch(fc=RED,label="present in agent, absent from the battery"),
   mp.Patch(fc="white",ec="#bdbdbd",lw=0.6,label="not present in this agent")]
a1.legend(handles=h,fontsize=7.2,frameon=False,ncol=3,loc="upper center",
          bbox_to_anchor=(1.16,-0.245))

cov=[len(gmap[s]&panel) for s in short]; mis=[len(gmap[s]-panel) for s in short]
x=np.arange(n)
a3.bar(x,cov,.60,color=BLU,edgecolor="black",lw=.6,label="covered by the battery")
a3.bar(x,mis,.60,bottom=cov,color=RED,edgecolor="black",lw=.6,label="not covered")
a3.set_xticks(x); a3.set_xticklabels(short,fontsize=7.4,fontweight="bold",rotation=0)
a3.set_ylabel("Number of groups")
a3.set_ylim(0,5.1); a3.set_yticks([0,1,2,3])
zero=[i for i,c in enumerate(cov) if c==0]
z0,z1=min(zero)-0.34,max(zero)+0.34
a3.plot([z0,z1],[3.28,3.28],color=RED,lw=1.8,solid_capstyle="butt")
for xx in (z0,z1): a3.plot([xx,xx],[3.28,3.10],color=RED,lw=1.8)
a3.text((z0+z1)/2,3.42,"share nothing with\nthe battery",
        ha="center",va="bottom",fontsize=7.0,color=RED,fontweight="bold",linespacing=1.3)
a3.legend(fontsize=6.8,frameon=False,loc="upper left",bbox_to_anchor=(-0.02,1.045),handlelength=1.2)
a3.grid(axis="y",alpha=.25,lw=.6)
for s in ("top","right"): a3.spines[s].set_visible(False)
a3.set_title("(c)  Uncovered groups per agent",loc="left",fontsize=9.3,fontweight="bold",pad=8)

nn=cov_j["agent_nn"]; thr=cov_j["thr"]
FULL={"HD":"Sulfur mustard HD","HN-3":"Nitrogen mustard HN-3","L":"Lewisite L",
      "GA":"Tabun GA","GB":"Sarin GB","GD":"Soman GD","GF":"Cyclosarin GF","VX":"VX"}
bat={e for e in inp if inp[e]}
rows=sorted(((nn[FULL[s0]],len(agel[s0]-bat),s0) for s0 in short))
N=len(rows)
for i,(d0,m0,s0) in enumerate(rows):
    y=N-1-i; c=RED if m0>0 else BLU
    a4.plot([0,d0],[y,y],color=c,lw=1.4,alpha=.45,zorder=2,solid_capstyle="butt")
    a4.scatter(d0,y,s=72,color=c,edgecolor="black",lw=.8,zorder=3)
    a4.text(d0+0.34,y,str(m0),va="center",ha="left",fontsize=7.4,
            color=c,fontweight="bold")
a4.axvline(thr,color="#888",ls="--",lw=1.2,zorder=1)
a4.text(thr+0.18,N-1.62,"domain cutoff",ha="left",va="center",fontsize=6.9,color="#666")
a4.set_yticks([N-1-i for i in range(N)])
a4.set_yticklabels([r[2] for r in rows],fontsize=7.6,fontweight="bold")
a4.set_xlabel("Distance to the nearest battery chemical\n(nearest neighbour, standardised descriptors)",fontsize=7.6)
a4.set_xlim(0,14.2); a4.set_ylim(-0.75,N-0.05)
a4.tick_params(labelsize=7.4,length=0)
a4.grid(axis="x",alpha=.25,lw=.6)
for sp in ("top","right","left"): a4.spines[sp].set_visible(False)
h4=[plt.Line2D([],[],marker="o",ls="",ms=6.5,mfc=RED,mec="black",mew=.7,
               label="misses at least one element"),
    plt.Line2D([],[],marker="o",ls="",ms=6.5,mfc=BLU,mec="black",mew=.7,
               label="misses none")]
lg=a4.legend(handles=h4,fontsize=6.8,frameon=False,loc="upper right",
          bbox_to_anchor=(1.03,1.035),handletextpad=0.3,
          title="number beside point = elements missing",
          alignment="left",labelspacing=0.35)
lg.get_title().set_fontsize(6.8); lg.get_title().set_color("#555")
a4.set_title("(d)  Distance does not track the gap",
             loc="left",fontsize=9.3,fontweight="bold",pad=8)
fig.savefig("F1_coverage.png",dpi=600,facecolor="white",transparent=False)
print("cov",cov); print("mis",mis)
