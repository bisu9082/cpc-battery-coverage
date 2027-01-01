"""Breakthrough fractions for the published agent pairs at fixed horizons.

Each pair is an observation of breakthrough time: exact (a reported time),
right-censored (no breakthrough by the test limit) or interval-censored
(bracketed between two reported times).  The fraction broken through by a
horizon is 1 - S(horizon), with S the nonparametric maximum-likelihood
estimate of Turnbull (1976), which reduces to the Kaplan-Meier product-limit
estimate when no observation is interval-censored.

Reported per agent and horizon:
  naive   events / all pairs (every censored record read as a pass)
  F       1 - S(horizon) from the Turnbull / Kaplan-Meier estimate; None when
          the horizon lies beyond the longest test for that agent
  n_tested   pairs whose test ran at least to the horizon
  n_known    pairs whose status at the horizon is known (tested to the
             horizon, or breakthrough recorded earlier)
"""
import csv,json,math
INF=float('inf')
R=list(csv.DictReader(open("data/agents_interval.csv")))
for r in R:
    r['lower']=float(r['lower']); r['upper']=None if r['upper'] in ('','None') else float(r['upper'])
    r['limit']=float(r['test_limit_min'])

def as_interval(r):
    """(L, R]: the event time lies in it.  Exact time t is the degenerate [t, t]."""
    if r['kind']=='right': return (r['limit'],INF)
    if r['kind']=='exact': return (r['lower'],r['lower'])
    return (r['lower'],r['upper'])

def turnbull(iv,tol=1e-12,itmax=100000):
    """NPMLE of the event-time distribution from intervals (L, R] (or [t, t]).
    Returns the Turnbull innermost intervals and their probability masses."""
    Ls=sorted({L for L,_ in iv}); Rs=sorted({Rr for _,Rr in iv})
    cand=[]
    for L in Ls:                      # innermost: a left endpoint followed by the
        nxt=[x for x in Rs if x>=L]   # nearest right endpoint with no other left endpoint between
        if not nxt: continue
        Rr=nxt[0]
        if not any(L<l2<=Rr and l2!=L for l2 in Ls if not (l2==Rr and L==Rr)) or L==Rr:
            cand.append((L,Rr))
    cand=sorted(set(cand))
    def inside(c,o):                  # is candidate c contained in observation o
        (cl,cr),(ol,orr)=c,o
        if ol==orr: return cl==cr==ol
        if cl==cr: return ol<cl<=orr
        return ol<=cl and cr<=orr
    A=[[1.0 if inside(c,o) else 0.0 for c in cand] for o in iv]
    assert all(sum(row)>0 for row in A),"observation with no support"
    p=[1.0/len(cand)]*len(cand)
    for _ in range(itmax):
        new=[0.0]*len(cand)
        for row in A:
            den=sum(a*q for a,q in zip(row,p))
            for j,a in enumerate(row): new[j]+=a*p[j]/den
        new=[x/len(iv) for x in new]
        if max(abs(a-b) for a,b in zip(new,p))<tol: p=new; break
        p=new
    return cand,p

def F_at(rows,H):
    iv=[as_interval(r) for r in rows]
    if max(r['limit'] for r in rows)<H: return None
    cand,p=turnbull(iv)
    lo=sum(q for (cl,cr),q in zip(cand,p) if cr<=H)            # mass certainly at or before H
    hi=sum(q for (cl,cr),q in zip(cand,p) if cl<H or cl==cr<=H) # mass possibly at or before H
    return lo,hi

out={}
for ag in sorted({r['agent'] for r in R}):
    rows=[r for r in R if r['agent']==ag]; ev=[r for r in rows if r['kind']!='right']
    rec={'n':len(rows),'events':len(ev),'naive':len(ev)/len(rows)}
    for H in (480,1440,2880):
        f=F_at(rows,H)
        known=[r for r in rows if r['limit']>=H or (r['kind']!='right' and (r['upper'] if r['kind']=='interval' else r['lower'])<=H)]
        rec[str(H)]={'F':None if f is None else round(f[0],4),'F_upper':None if f is None else round(f[1],4),
                     'n_tested':sum(1 for r in rows if r['limit']>=H),'n_known':len(known)}
    out[ag]=rec
    print(f"{ag:14s} n={rec['n']} events={rec['events']} naive={rec['naive']:.2f} | "+" | ".join(f"{H}: F={rec[str(H)]['F']} (tested {rec[str(H)]['n_tested']}, known {rec[str(H)]['n_known']})" for H in (480,1440,2880)))
tot=len(R)
for H in (480,1440,2880):
    print(f"horizon {H}: tested to horizon {sum(o[str(H)]['n_tested'] for o in out.values())}, status known {sum(o[str(H)]['n_known'] for o in out.values())} of {tot}")
json.dump(out,open("data/interval_results.json","w"),indent=1)
