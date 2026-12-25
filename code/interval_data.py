import csv,json
# lower, upper in minutes. upper=None means right-censored beyond lower.
# exact event -> lower=upper=t
R=[]
def add(maker,fab,method,limit,agent,lo,hi,kind):
    R.append(dict(maker=maker,fabric=fab,method=method,test_limit_min=limit,
                  agent=agent,lower=lo,upper=hi,kind=kind))

# Kappler, ASTM F739 normalised BT, test limit 480 min
K=[("Z200","Mustard (HD)",240,240,"exact"),("Z200","Lewisite (L)",480,None,"right"),
   ("Z200","Sarin (GB)",480,None,"right"),
   ("Z300","Mustard (HD)",480,None,"right"),("Z300","Lewisite (L)",240,240,"exact"),
   ("Z300","Sarin (GB)",480,None,"right"),("Z300","VX",480,None,"right"),
   ("Z500","Mustard (HD)",480,None,"right"),("Z500","Lewisite (L)",480,None,"right"),
   ("Z500","Sarin (GB)",480,None,"right"),("Z500","VX",480,None,"right"),
   ("Z500","Soman (GD)",60,None,"right")]
for fab,ag,lo,hi,k in K:
    add("Kappler",fab,"ASTM F739",480 if ag!="Soman (GD)" else 60,ag,lo,hi,k)

# Ansell AlphaTec 4000, FINABEL 0.7.C, 37C, limit 24 h = 1440 min
A4=[("Mustard (HD)",1440,None,"right"),("Lewisite (L)",300,300,"exact"),
    ("Sarin (GB)",1440,None,"right"),("Soman (GD)",1440,None,"right"),
    ("Tabun (GA)",1440,None,"right"),("VX",1440,None,"right")]
for ag,lo,hi,k in A4: add("Ansell","AlphaTec 4000","FINABEL 0.7.C",1440,ag,lo,hi,k)

# Ansell AlphaTec 5000
A5=[("Mustard (HD)",1060,1060,"exact"),        # 17:40
    ("Lewisite (L)",390,570,"interval"),        # >06:30 <09:30
    ("Sarin (GB)",1440,None,"right"),("VX",1440,None,"right")]
for ag,lo,hi,k in A5: add("Ansell","AlphaTec 5000","FINABEL 0.7.C",1440,ag,lo,hi,k)

# Lakeland Interceptor Plus, FINABEL, limit 24 h
for ag in ["Mustard (HD)","Lewisite (L)","Sarin (GB)","Soman (GD)","Tabun (GA)","VX"]:
    add("Lakeland","Interceptor Plus","FINABEL",1440,ag,1440,None,"right")

# Respirex Chemprotex 300, FINABEL 0.7.C, 37C, limit 48 h = 2880 min
for ag in ["Mustard (HD)","Sarin (GB)","Soman (GD)","VX"]:
    add("Respirex","Chemprotex 300","FINABEL 0.7.C",2880,ag,2880,None,"right")

with open("data/agents_interval.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(R[0].keys())); w.writeheader(); w.writerows(R)
import collections
print("pairs:",len(R),"| fabrics:",len({r['fabric'] for r in R}),"| makers:",len({r['maker'] for r in R}))
print("kinds:",dict(collections.Counter(r['kind'] for r in R)))
print("\ntest limits used (min):",dict(collections.Counter(r['test_limit_min'] for r in R)))
print("\nper agent: tested / events")
for ag in sorted({r['agent'] for r in R}):
    s=[r for r in R if r['agent']==ag]
    ev=sum(1 for r in s if r['kind'] in ('exact','interval'))
    lims=sorted({r['test_limit_min'] for r in s})
    print(f"  {ag:14s} n={len(s)}  events={ev}  limits={lims}")
