import json,re,csv,collections

def mils_to_um(v): return v*25.4
def oz_to_gsm(v): return v*33.906

# ---------- physical properties ----------
pages=json.load(open("data/dupont_pages.json"))
phys={}
for p in pages:
    t=re.sub(r'\s+',' ',p['title']).replace('DuPont™','').replace('®','').replace('™','').strip()
    if not t or t=='Featured Products': continue
    d=p['phys']
    def num(s):
        m=re.search(r'([\d.]+)',s or ''); return float(m.group(1)) if m else None
    th=d.get('Thickness'); bw=d.get('Basis Weight')
    if th and 'mils' in th: th_um=mils_to_um(num(th))
    elif th and 'µm' in th: th_um=num(th)
    else: th_um=None
    if bw and 'oz' in bw: bw_g=oz_to_gsm(num(bw))
    elif bw and 'g/m' in bw: bw_g=num(bw)
    else: bw_g=None
    if t not in phys and (th_um or bw_g):
        phys[t]={'thickness_um':round(th_um,1) if th_um else None,
                 'basis_weight_gsm':round(bw_g,1) if bw_g else None}

# map guide fabric groups -> product with physical data
MAP={"Tychem C/C2":"Tychem 2000 C","Tychem 4000":"Tychem 4000",
     "Tychem F/F2/ThermoPro":"Tychem 6000 F","Tychem TK":"Tychem 10000"}

def cls_from_bt(bt):
    if bt is None: return None
    s=str(bt).strip()
    if s.lower() in ('imm','immediate','nm'): return 0
    m=re.match(r'>?(\d+)',s)
    if not m: return None
    v=int(m.group(1))
    for thr,c in [(480,6),(240,5),(120,4),(60,3),(30,2),(10,1)]:
        if v>=thr: return c
    return 0

recs=[]
guide=json.load(open("data/dupont_guide_raw.json"))
for r in guide:
    for fab,prod in MAP.items():
        cell=r.get(fab)
        if not cell: continue
        en=cell.get('EN'); en=int(en) if en and en.isdigit() else None
        if en is None: en=cls_from_bt(cell.get('BT10'))
        if en is None: continue
        ph=phys.get(prod,{})
        recs.append({'source':'DuPont Permeation Guide 2015','maker':'DuPont','fabric':prod,
                     'chemical':r['chemical'],'cas':r['cas'],'state':r['state'],
                     'bt_1_0_min':cell.get('BT10'),'en_class':en,
                     'thickness_um':ph.get('thickness_um'),'basis_weight_gsm':ph.get('basis_weight_gsm')})

# product pages with permeation tables
for p in pages:
    if p['n_perm']==0: continue
    t=re.sub(r'\s+',' ',p['title']).replace('®','').strip()
    ph=phys.get(t,{})
    for row in p['perm']:
        chem,state,cas=row[0],row[1],row[2]
        bt10=row[5] if len(row)>5 else None
        en=row[6] if len(row)>6 else None
        en=int(en) if (en or '').strip().isdigit() else cls_from_bt(bt10)
        if en is None: continue
        recs.append({'source':'DuPont product page','maker':'DuPont','fabric':t,
                     'chemical':chem,'cas':cas,'state':state,'bt_1_0_min':bt10,'en_class':en,
                     'thickness_um':ph.get('thickness_um'),'basis_weight_gsm':ph.get('basis_weight_gsm')})

# Microgard / Microchem
txt=open("pdfs/microgard_chart.txt").read().splitlines()
cur=None
for line in txt:
    m=re.search(r'(Microgard® ?\d+(?: Plus)?|Microchem® ?\d+)',line)
    if m: cur=m.group(1).replace('®','').strip()
    mm=re.match(r'\s*(.+?)\s{2,}(\d{2,7}-\d{2}-\d)\s+(.*)$',line)
    if mm and cur:
        chem,cas,rest=mm.groups()
        bt=re.search(r'(>?\s?\d{1,4})\s+([0-6])\b',rest)
        if not bt: continue
        recs.append({'source':'Microgard permeation chart','maker':'Ansell/Microgard','fabric':cur,
                     'chemical':chem.strip(),'cas':cas,'state':None,
                     'bt_1_0_min':bt.group(1).replace(' ',''),'en_class':int(bt.group(2)),
                     'thickness_um':None,'basis_weight_gsm':None})

# dedupe
seen=set(); out=[]
for r in recs:
    k=(r['fabric'],r['cas'],r['chemical'],r['en_class'])
    if k in seen: continue
    seen.add(k); out.append(r)

with open("data/suitgate_permeation.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
json.dump(phys,open("data/fabric_physical.json","w"),indent=1)

print("TOTAL labelled records:",len(out))
print("distinct fabrics:",len({r['fabric'] for r in out}))
print("distinct chemicals (CAS):",len({r['cas'] for r in out}))
print("\nrecords with BOTH thickness and basis weight:",
      sum(1 for r in out if r['thickness_um'] and r['basis_weight_gsm']))
print("\n-- per fabric --")
c=collections.Counter(r['fabric'] for r in out)
for k,v in c.most_common():
    ph=phys.get(k,{})
    print(f"  {k:24s} n={v:5d}  thk={ph.get('thickness_um')}  bw={ph.get('basis_weight_gsm')}")
print("\n-- EN class distribution --")
cc=collections.Counter(r['en_class'] for r in out)
for k in sorted(cc): print(f"  class {k}: {cc[k]}")
fail=sum(v for k,v in cc.items() if k<3)
print(f"\nFAIL (class<3, <60 min): {fail}  ({100*fail/len(out):.1f}%)")
print("\n-- physical property table (all fabrics scraped) --")
for k,v in sorted(phys.items()): print(f"  {k:28s} {v}")
