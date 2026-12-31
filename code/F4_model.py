import json,matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8})
m=pd.read_csv("data/agent_predictions.csv")
ev=json.load(open("data/agent_eval.json"))
m=pd.DataFrame(ev); m['P_hold_480']=m['P_hold_480'].astype(float)
m['AD_dist']=m['AD_dist'].astype(float); m['E']=m['E'].astype(int)
SHORT={'Mustard (HD)':'HD','Lewisite (L)':'L','Sarin (GB)':'GB','Soman (GD)':'GD','VX':'VX'}
m['label']=m['agent'].map(lambda a: SHORT.get(a,a))+"  /  "+m['fabric']

fig,(a1,a2)=plt.subplots(1,2,figsize=(7.6,4.3))
fig.subplots_adjust(left=0.135,right=0.975,top=0.845,bottom=0.215,wspace=0.40)

# (a)
m2=m.sort_values('P_hold_480')
y=np.arange(len(m2))
col=["#b03030" if e==1 else "#2a6090" for e in m2.E]
a1.barh(y,m2.P_hold_480,color=col,height=0.68)
a1.set_yticks(y); a1.set_yticklabels(m2.label,fontsize=7)
a1.set_xlim(0,1.08); a1.set_xlabel("Model P(hold for 480 min)")
a1.axvline(0.5,color="#888",ls=":",lw=1)
for yy,v,e in zip(y,m2.P_hold_480,m2.E):
    a1.text(v+0.015,yy,f"{v:.2f}",va="center",fontsize=6.8,
            color="#b03030" if e==1 else "#444444",fontweight="bold" if e==1 else "normal")
a1.set_title("(a)  Trained on 327 industrial pairs,\n       the model clears every agent",
             loc="left",fontsize=9,fontweight="bold",pad=8)
h=[plt.Line2D([],[],marker='s',ls='',ms=7,color="#b03030",label="actually broke through at 240 min"),
   plt.Line2D([],[],marker='s',ls='',ms=7,color="#2a6090",label="held past the test limit")]
a1.legend(handles=h,fontsize=6.8,frameon=False,loc="upper center",bbox_to_anchor=(0.5,-0.165),ncol=1)
a1.grid(axis="x",alpha=0.25,lw=0.6)

# (b)
cls=[]
for _,r in m.iterrows():
    a=r['agent']
    cls.append("arsenical" if "Lewisite" in a else ("sulfur mustard" if "Mustard" in a else "organophosphorus"))
m['cls']=cls
cmap={"arsenical":"#b03030","sulfur mustard":"#c98f2a","organophosphorus":"#2a6090"}
for c in cmap:
    s=m[m.cls==c]
    a2.scatter(s.AD_dist,s.P_hold_480,s=70,color=cmap[c],edgecolor="black",lw=0.7,label=c,zorder=3)
THR=3.51   # 95th percentile of training 5-NN distance, from src/aft.py
a2.axvline(THR,color="#888",ls="--",lw=1.1)
a2.text(THR-0.08,0.965,"AD cutoff",rotation=90,ha="right",va="top",fontsize=7,color="#666")
a2.annotate("flagged IN-domain, yet zero\narsenic-bearing compounds\nexist in the training set",
            xy=(1.68,0.804),xytext=(2.45,0.995),fontsize=7.0,color="#b03030",ha="center",va="top",
            linespacing=1.4,arrowprops=dict(arrowstyle="->",color="#b03030",lw=1.2,
            connectionstyle="arc3,rad=0.25"))
a2.set_xlabel("Applicability-domain distance\n(5-NN, standardised descriptors)")
a2.set_ylabel("Model P(hold for 480 min)")
a2.set_xlim(1.2,5.0); a2.set_ylim(0.74,1.02)
a2.set_title("(b)  The domain check flags\n       the wrong molecules",loc="left",fontsize=9,fontweight="bold",pad=8)
a2.legend(fontsize=6.9,frameon=False,loc="lower left",bbox_to_anchor=(-0.02,-0.02))
a2.grid(alpha=0.25,lw=0.6)
fig.savefig("F4_model.png",dpi=600,facecolor="white",transparent=False); print("ok")
