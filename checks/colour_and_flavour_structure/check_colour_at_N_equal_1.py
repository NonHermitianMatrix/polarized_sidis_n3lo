import re,sys
txt=open(sys.argv[1]).read().replace('\\\n',''); txt=re.sub(r'\s+','',txt)
labels=re.findall(r'"(\w+)"-><\|"F1"',txt); exprs=re.findall(r'"DtimesF"->(.*?),"atN3"',txt)
for (ch,F),e in zip([(c,F) for c in labels for F in ('F1','F2')],exprs):
    e=re.sub(r'`[0-9.]*','',e); acc={}
    for sg,c,mon in re.findall(r'([+-]?)([0-9.]+(?:\*\^-?[0-9]+)?)((?:\*[A-Za-z0-9]+(?:\^[0-9]+)?)*)',e):
        v=float(c.replace('*^','e'))*(-1 if sg=='-' else 1); n=0; key=[]
        for f in [f for f in mon.split('*') if f]:
            b,_,p=f.partition('^'); p=int(p) if p else 1
            if b=='SUNN': n=p
            else: key.append(f)
        acc.setdefault('*'.join(sorted(key)) or '1',[]).append((n,v))
    print(ch,F,' | '.join(f"{k}: {sum(v for n,v in l)/max(abs(v) for n,v in l):+.1e}" for k,l in acc.items()))
