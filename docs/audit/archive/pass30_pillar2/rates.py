# blind base rates: atha, alyr, bole only
import sys,re,pickle,collections; S=sys.argv[1]; import numpy as np
from pathlib import Path
rows,al,wgt,one,syno,anc=pickle.load(open(S+'/rows.pkl','rb'))
inv={v:k for k,v in al.items()}; binv={b:a for a,v in wgt.items() for b in v}
def load(p,m):
    H={}
    for l in open(p):
        c=l.rstrip('\n').split('\t'); a=m.get(c[0])
        if a!=c[5] or c[4]!='+' or anc.get(a) not in('gbM','UM'): continue
        if c[0] in H and H[c[0]][0]>=int(c[10]): continue
        cs=[x for x in c if x.startswith('cs:Z:')][0][5:]; q=[]; 
        for o,s in re.findall(r'([=*+\-~])([A-Za-z0-9]+)',cs):
            if o=='=': q.append(s.upper())
            elif o=='*': q.append(s[1].upper())
            elif o=='-': q.append('-'*len(s))
        H[c[0]]=(int(c[10]),a,int(c[7]),''.join(q))
    return H
L=load(S+'/alyr.paf',inv); Bo=load(S+'/bole.paf',binv); D='/home/oliver/data/weft_phase_ext/rotational_origin_dev/brassicaceae_dev/_tmp_p2_cds/atha_cds.fa'
fa={};n=None
for l in open(D):
    if l[0]=='>': n=l[1:].strip(); fa[n]=[]
    else: fa[n].append(l.strip())
fa={k:''.join(v) for k,v in fa.items()}; La={v[1]:v for v in L.values()}
fd={x+y for x,y in('CT','GT','TC','CC','AC','GC','CG','GG')}
R=collections.defaultdict(lambda:[0,0,0]); per=collections.defaultdict(list)
for v in Bo.values():
    a=v[1]
    if a not in La: continue
    s=fa[a]; l=La[a]; c='strict1:1' if a in one else 'multi-copy'; n=k=n4=k4=0
    for m in re.finditer('CG',s):
        i=m.start(); x,y=i-l[2],i-v[2]
        if x<0 or y<0 or l[3][x:x+2]!='CG' or len(v[3])<y+2: continue
        b=v[3][y:y+2]
        if '-' in b or 'N' in b: continue
        t=b in('TG','CA'); n+=1; k+=t
        ok4=(i%3==2 and s[i-2:i] in fd and b!='CA') or (i%3==0 and False)
        ok4b=(i%3==1 and False)
        if i%3==2 and s[i-2:i] in fd: n4+=1; k4+=(b=='TG')
        if i%3==1 and s[i-1:i+1] in fd: n4+=1; k4+=(b=='CA')
    z=R[(anc[a],c)]; z[0]+=1; z[1]+=n; z[2]+=k; z=R[(anc[a],c+' 4D')]; z[0]+=1; z[1]+=n4; z[2]+=k4; per[(anc[a],c)].append((n,k)); per[(anc[a],c+' 4D')].append((n4,k4))
print('bole != CpG where atha = alyr = CpG (CDS); CG->TG/CA fraction. Shared-stem changes included.')
tot={r['a']:r['ncds'] for r in rows}
for k,v in sorted(R.items()):
    q=np.array(per[k],float); p=v[2]/v[1]; q=q[q[:,0]>0]; phi=((q[:,1]-q[:,0]*p)**2/(q[:,0]*p*(1-p))).sum()/(len(q)-1); nn=np.array([x[0] for x in per[k]])
    print(k,'gene copies',v[0],'conserved CpG per gene %.1f'%(v[1]/v[0]),'rate %.3f'%p,'overdispersion %.2f'%phi)
for c in('gbM','UM'): print(c,'atha CDS CpG per gene %.1f'%np.mean([r['ncds'] for r in rows if r['anc_cls']==c]))
