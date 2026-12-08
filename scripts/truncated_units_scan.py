import glob,random,re,sys
from collections import Counter,defaultdict
from Bio import SeqIO
random.seed(20261106)
D=sys.argv[1]
COMP=str.maketrans('ACGTN','TGCAN')
rc=lambda s:s.translate(COMP)[::-1]
Y='CT'
full=lambda s,i: i+5<=len(s) and s[i] in Y and s[i+3:i+5]=='GG'
def unit_at(s,i):
    """units allowed at i, as (length,label)"""
    o=[]
    if full(s,i): o.append((5,'F'))
    if i+4<=len(s) and s[i] in Y and s[i+2:i+4]=='GG': o.append((4,'T4'))   # YNGG
    if i+3<=len(s) and s[i] in Y and s[i+1:i+3]=='GG': o.append((3,'T3'))   # YGG
    if i+6<=len(s) and s[i] in Y and s[i+4:i+6]=='GG': o.append((6,'X6'))   # YNNNGG
    return o
def triads(s):
    """full unit, then middle unit, then full unit. returns list of (start,mid_label,text)"""
    out=[]
    for i in range(len(s)-4):
        if not full(s,i): continue
        for L,lab in unit_at(s,i+5):
            if full(s,i+5+L): out.append((i,lab,s[i:i+5+L+5]))
    return out
def tail_trunc(s):
    """two full units in a row followed by a short unit, or short unit then two full"""
    out=[]
    for i in range(len(s)-9):
        if full(s,i) and full(s,i+5):
            for L,lab in unit_at(s,i+10):
                if lab in('T4','T3'): out.append((i,lab,s[i:i+10+L]))
    return out
def dishuffle(s):
    if len(s)<4: return s
    while True:
        edges=defaultdict(list)
        for a,b in zip(s,s[1:]): edges[a].append(b)
        for k in edges: random.shuffle(edges[k])
        last=s[-1]; ok=True; le={v:edges[v][-1] for v in edges if v!=last}
        for v in le:
            seen={v}; x=v
            while x!=last:
                x=le.get(x)
                if x is None or x in seen: ok=False; break
                seen.add(x)
            if not ok: break
        if not ok: continue
        idx={k:0 for k in edges}; out=[s[0]]; cur=s[0]
        for _ in range(len(s)-1):
            e=edges.get(cur)
            if e is None or idx[cur]>=len(e): break
            out.append(e[idx[cur]]); idx[cur]+=1; cur=out[-1]
        if len(out)==len(s): return ''.join(out)
tot=Counter(); totexp=Counter()
for f in sorted(glob.glob(D+'/*.gb')):
    r=SeqIO.read(f,'genbank'); s=str(r.seq).upper(); n=f.split('/')[-1]; st=n[:-3].split('_')
    a=[x for x in r.features if x.type=='repeat_region'][0]; a0,a1=int(a.location.start),int(a.location.end)
    segs=[]
    for x in r.features:
        note=' '.join(x.qualifiers.get('note',[]))
        m=re.search(r'direct repeat (R\d+)',note) if x.type=='repeat_unit' else re.search(r'spacer (S\d+)',note) if x.type=='misc_feature' else None
        if m: segs.append((int(x.location.start),int(x.location.end),m.group(1)))
    segs.sort()
    def where(p,L):
        return '/'.join(nm for b,e,nm in segs if p<e and p+L>b) or 'flank'
    print('==',st[0],st[1],st[-1],st[-2],'array',a0+1,a1)
    for strand,seq in (('+',s),('-',rc(s))):
        ar=seq[a0:a1] if strand=='+' else seq[len(s)-a1:len(s)-a0]
        off=a0 if strand=='+' else len(s)-a1
        t=triads(ar); c=Counter(l for _,l,_ in t)
        print(' strand',strand,'array triads',dict(c))
        for i,l,x in t:
            if l!='F':
                p=off+i if strand=='+' else None
                loc=where(p,len(x)) if strand=='+' else 'rev'
                print('   ',l,x,'at',(p+1) if p is not None else '-',loc)
        if strand=='+':
            for i,l,x in tail_trunc(ar):
                print('    run-end',l,x,'at',off+i+1,where(off+i,len(x)))
            fl=seq[:a0]+'NNNNNNNNNN'+seq[a1:]; tf=Counter(l for _,l,_ in triads(fl))
            print('   flank triads',dict(tf),'per kb T4 %.3f'%(1000*tf['T4']/len(fl)))
            N=3000; cnt=Counter(); ge=0; obs=c['T4']
            pieces=[ar]  # whole-array shuffle keeps dinucleotides
            for _ in range(N):
                d=Counter(l for _,l,_ in triads(dishuffle(ar)))
                cnt.update(d); ge+=d['T4']>=obs
            print('   null per array: T4 %.3f X6 %.3f F %.3f | P(T4>=obs)=%.4f'%(cnt['T4']/N,cnt['X6']/N,cnt['F']/N,(ge+1)/(N+1)))
            tot.update(c)
            for k in('T4','X6','F','T3'): totexp[k]+=cnt[k]/N
print('TOTAL observed effector strand',dict(tot)); print('TOTAL expected',{k:round(v,2) for k,v in totexp.items()})
