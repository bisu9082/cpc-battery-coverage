import csv,json,matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8})
R=list(csv.DictReader(open("data/agents_interval.csv")))
for r in R:
    r['lower']=float(r['lower']); r['upper']=None if r['upper'] in ('','None') else float(r['upper'])
    r['limit']=float(r['test_limit_min'])
SH={'Mustard (HD)':'HD','Lewisite (L)':'L','Sarin (GB)':'GB','Soman (GD)':'GD','Tabun (GA)':'GA','VX':'VX'}
MK={'Kappler':'#2a6090','Ansell':'#1d6b3f','Lakeland':'#9a6f1f','Respirex':'#7a4f9a'}
order=['Kappler','Ansell','Lakeland','Respirex']
R.sort(key=lambda r:(order.index(r['maker']),r['fabric'],SH[r['agent']]))

fig=plt.figure(figsize=(8.0,8.3))
gs=fig.add_gridspec(2,1,height_ratios=[1.62,1.0],hspace=0.46)
fig.subplots_adjust(left=0.325,right=0.975,top=0.955,bottom=0.075)
a1=fig.add_subplot(gs[0]); a2=fig.add_subplot(gs[1])

n=len(R)
for i,r in enumerate(R):
    y=n-1-i; c=MK[r['maker']]
    a1.plot([1,r['limit'] if r['kind']=='right' else r['lower']],[y,y],lw=2.6,color=c,alpha=.45,solid_capstyle='butt')
    if r['kind']=='exact':
        a1.plot([r['lower']],[y],marker='o',ms=6.5,mfc='#b03030',mec='black',mew=.7,zorder=4)
    elif r['kind']=='interval':
        a1.plot([r['lower'],r['upper']],[y,y],lw=4.2,color='#b03030',solid_capstyle='butt',zorder=4)
    else:
        a1.plot([r['limit']],[y],marker='>',ms=6,mfc=c,mec='black',mew=.5,zorder=4)
a1.set_yticks(range(n))
a1.set_yticklabels([f"{r['fabric']}  {SH[r['agent']]}" for r in R][::-1],fontsize=6.4)
a1.set_xscale('log'); a1.set_xlim(30,4200)
for t,lab in [(480,'480 min'),(1440,'24 h'),(2880,'48 h')]:
    a1.axvline(t,color='#999',ls='--',lw=.9)
    a1.text(t,n+0.3,lab,ha='center',fontsize=6.9,color='#666')
a1.set_xlabel("Time (min, log scale)")
a1.set_ylim(-1,n+1.4)
a1.set_title("(a)  Horizon and test method are both fixed by the source",
             loc="left",fontsize=9.2,fontweight="bold",pad=18)
h=[plt.Line2D([],[],marker='o',ls='',ms=6,mfc='#b03030',mec='black',label='breakthrough observed'),
   plt.Line2D([],[],marker='>',ls='',ms=6,mfc='#888',mec='black',label='no breakthrough by the horizon')]
h+=[plt.Line2D([],[],lw=3,color=MK[m],alpha=.5,label=m) for m in order]
a1.legend(handles=h,fontsize=6.6,frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(0.5,-0.255))
a1.grid(axis='x',alpha=.2,lw=.6)
# test regime stated by each source document, shown as brackets in the left gutter
REG={'ASTM F739':'ASTM\nF739','MIL-STD-282 and/or NFPA 1994':'MIL-STD-282\n/ NFPA 1994','FINABEL 0.7.C':'FINABEL','FINABEL':'FINABEL'}
grp=[]; 
for i,r in enumerate(R):
    g=REG[r['method']]
    if grp and grp[-1][0]==g: grp[-1][2]=i
    else: grp.append([g,i,i])
tr=a1.get_yaxis_transform()
for g,i0,i1 in grp:
    y0,y1=n-1-i0+0.38,n-1-i1-0.38
    a1.plot([-0.232,-0.232],[y0,y1],transform=tr,color="#444",lw=1.1,clip_on=False)
    for yy in (y0,y1): a1.plot([-0.232,-0.224],[yy,yy],transform=tr,color="#444",lw=1.1,clip_on=False)
    a1.text(-0.242,(y0+y1)/2,g,transform=tr,ha="right",va="center",fontsize=6.3,
            color="#222",fontweight="bold",linespacing=1.25,clip_on=False)
gd=[i for i,r in enumerate(R) if r['fabric']=='Z500' and SH[r['agent']]=='GD']
if gd:
    ygd=n-1-gd[0]
    a1.annotate("60 min horizon; the other four agents\nin the same table run to 480 min",
                xy=(68,ygd),xytext=(560,ygd),fontsize=6.4,color="#b03030",
                ha="left",va="center",linespacing=1.35,fontweight="bold",
                bbox=dict(fc="white",ec="none",alpha=0.92,pad=1.6),
                arrowprops=dict(arrowstyle="->",color="#b03030",lw=1.0))

res=json.load(open("data/interval_results.json"))
ags=['Lewisite (L)','Mustard (HD)','Sarin (GB)','VX','Soman (GD)','Tabun (GA)']
naive=[]; aware=[]; effn=[]; nom=[]
for ag in ags:
    rows=[r for r in R if r['agent']==ag]
    nom.append(len(rows))
    naive.append(sum(1 for r in rows if r['kind'] in ('exact','interval'))/len(rows))
    d=res[ag]['1440']; aware.append(d['F'] if d['F'] is not None else 0); effn.append(d['n_known'])
x=np.arange(len(ags)); w=.36
a2.bar(x-w/2,naive,w,color='#9fb8cc',edgecolor='black',lw=.6,label='naive: pool every “>limit” as a pass')
a2.bar(x+w/2,aware,w,color='#b03030',edgecolor='black',lw=.6,label='censoring-aware estimate at 24 h (Turnbull)')
for i,(nv,aw,e,nn) in enumerate(zip(naive,aware,effn,nom)):
    if aw>nv: a2.annotate("",xy=(i+w/2,aw+.03),xytext=(i-w/2,nv+.03),
        arrowprops=dict(arrowstyle="->",color="#b03030",lw=1.1,connectionstyle="arc3,rad=-0.3"))
    a2.text(i,-0.085,f"{e} of {nn}",ha='center',fontsize=6.8,color='#555')
a2.set_xticks(x); a2.set_xticklabels([SH[a] for a in ags],fontsize=8.6,fontweight='bold')
a2.set_ylabel("Breakthrough fraction")
a2.set_ylim(-0.14,1.0)
a2.text(-0.012,-0.085,'status known\nat 24 h',transform=a2.get_yaxis_transform(),ha='right',va='center',fontsize=6.4,color='#555')
a2.legend(fontsize=7.2,frameon=False,loc='upper right')
a2.set_title("(b)  Pooling without the horizon understates breakthrough",
             loc="left",fontsize=9.2,fontweight="bold",pad=8)
a2.grid(axis='y',alpha=.25,lw=.6)
for s in ('top','right'): a2.spines[s].set_visible(False)
fig.savefig("F2_censoring.png",dpi=600,facecolor="white",transparent=False); print("ok")
