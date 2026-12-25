import pdfplumber, re, json, sys
PDF = "probe/d62b3e6b.pdf"
CAS = re.compile(r'^\d{2,7}-\d{2}-\d$')
FABRICS = ["Tychem C/C2","Tychem 4000","Tychem F/F2/ThermoPro","Tychem TK"]

rows=[]
pages_used=0
with pdfplumber.open(PDF) as pdf:
    for pno,page in enumerate(pdf.pages,1):
        words = page.extract_words(use_text_flow=False, keep_blank_chars=False)
        if not words: continue
        # find fabric header x-centres on this page
        heads=[w for w in words if w['text'].startswith('Tychem') and w['top']<120]
        if len(heads)<2:
            continue
        # group header tokens into fabric blocks by x
        hx=sorted(set(round(w['x0']) for w in heads))
        # find the "mins"/"EN" sub-header x positions
        subs=[w for w in words if w['text'] in ('mins','EN') and w['top']<160]
        if len(subs)<6: continue
        xs=sorted(subs,key=lambda w:w['x0'])
        # build column centres: expect repeating [mins, mins, EN] per fabric
        cols=[]
        cur=[]
        for w in xs:
            cur.append(w)
            if w['text']=='EN':
                cols.append(cur); cur=[]
        if not cols: continue
        pages_used+=1
        # group words into lines
        lines={}
        for w in words:
            if w['top']<165: continue
            key=round(w['top']/3)
            lines.setdefault(key,[]).append(w)
        for key in sorted(lines):
            ws=sorted(lines[key],key=lambda w:w['x0'])
            cas=[w for w in ws if CAS.match(w['text'])]
            if not cas: continue
            cas_w=cas[0]
            name=" ".join(w['text'] for w in ws if w['x1']<=cas_w['x0']-1).strip()
            if not name: continue
            state=None
            for w in ws:
                if w['text'] in ('Liquid','Gas','Solid') : state=w['text']
            rec={'page':pno,'chemical':name,'cas':cas_w['text'],'state':state}
            for ci,block in enumerate(cols):
                if ci>=len(FABRICS): break
                fab=FABRICS[ci]
                vals=[]
                for sub in block:
                    lo,hi = sub['x0']-16, sub['x1']+16
                    hit=[w['text'] for w in ws if w['x0']>=lo and w['x1']<=hi and not CAS.match(w['text']) and w['text'] not in ('Liquid','Gas','Solid')]
                    vals.append(hit[0] if hit else None)
                if any(v is not None for v in vals):
                    rec[fab]={'BT01':vals[0],'BT10':vals[1],'EN':vals[2]}
            rows.append(rec)
print("pages with tables:",pages_used,"rows:",len(rows))
json.dump(rows,open("data/dupont_guide_raw.json","w"),ensure_ascii=False,indent=1)
