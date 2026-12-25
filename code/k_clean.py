import json,re,collections,csv
K=json.load(open("data/kappler.json"))
AG={'505-60-2':'Mustard (HD)','107-44-8':'Sarin (GB)','541-25-3':'Lewisite (L)',
    '96-64-0':'Soman (GD)','50782-69-9':'VX'}
CAS=re.compile(r'^\d{2,7}-\d{2,3}-\d$')
def parse(s):
    s=(s or '').strip().replace(',','')
    if s.startswith('>'):
        m=re.search(r'([\d.]+)',s); return (float(m.group(1)),1) if m else (None,None)   # right-censored
    if s.startswith('<'):
        m=re.search(r'([\d.]+)',s); return (float(m.group(1)),2) if m else (None,None)   # left-censored
    m=re.match(r'^([\d.]+)$',s)
    return (float(m.group(1)),0) if m else (None,None)

recs=collections.defaultdict(dict)   # (fabric,cas) -> info
names={}
for d in K:
    fab=d['product']
    if fab=='Z100': continue
    for r in d['rows']:
        cas=r['cas'].strip()
        if not CAS.match(cas): continue
        if 'PENETRATION' in r['chemical'].upper(): continue   # liquid-penetration rows are a different test, not F739 permeation
        t,c=parse(r['result'])
        if t is None: continue
        key=(fab,cas)
        if key in recs:
            # conflicting duplicate: keep the more conservative (shorter) time
            old=recs[key]
            if (t,c)!=(old['t'],old['cens']):
                if t<old['t']: recs[key]={'t':t,'cens':c}
            continue
        recs[key]={'t':t,'cens':c}
        names.setdefault(cas,r['chemical'])

rows=[]
for (fab,cas),v in recs.items():
    rows.append({'fabric':fab,'cas':cas,'chemical':names[cas],
                 'is_agent':1 if cas in AG else 0,'agent_name':AG.get(cas,''),
                 't_min':v['t'],'censor':v['cens']})
with open("data/kappler_clean.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

print("pair records:",len(rows))
print("fabrics:",sorted({r['fabric'] for r in rows}))
print("unique CAS:",len({r['cas'] for r in rows}))
print("agent pairs:",sum(r['is_agent'] for r in rows))
print("\ncensoring:",collections.Counter(r['censor'] for r in rows))
print("\nchemicals measured on all 3 fabrics:",
      sum(1 for c,n in collections.Counter(r['cas'] for r in rows).items() if n==3))
print("\n-- agent pairs --")
for r in sorted([r for r in rows if r['is_agent']],key=lambda x:(x['agent_name'],x['fabric'])):
    tag={0:'exact',1:'>',2:'<'}[r['censor']]
    print(f"   {r['fabric']:6s} {r['agent_name']:14s} {tag:5s} {r['t_min']:.0f} min")
