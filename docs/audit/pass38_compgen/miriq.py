import gzip,re,sys,collections,statistics as st
from scipy.stats import mannwhitneyu
D=sys.argv[1]; DEV=(b'chr01\t',b'chr04\t',b'chr07\t',b'chr10\t')
def load(r,t):
    S={};multi=collections.defaultdict(set)
    for l in gzip.open(f'{D}/miriq_{r}_{t}.gz','rb'):
        if not l.startswith(DEV): continue
        c=l.decode('utf8','replace').rstrip().split('\t'); m=re.search(r'(NIM\d+)',c[8]); k=(c[0],int(c[3])); multi[k].add(m[1])
        s=re.search(r'([ACGT])>([ACGT])',c[8]); s=s.groups() if s else None
        if k not in S: S[k]=(m[1],float(c[5]),s)
    return S,sum(len(v)>1 for v in multi.values())
R={r:{t:load(r,t) for t in('RAP_pmhigh','RAP_pmmoderate','RAP_pmlow')} for r in('0.0','1.0','2.0','3.0')}
def cl(s):
    if s is None:return 'O'
    return 'ts' if s in(('G','A'),('C','T')) else 'tv' if s[0] in'GC' else 'AT'
for r in R:
    for t in ('RAP_pmhigh','RAP_pmmoderate'):
        S,m=R[r][t];c=collections.Counter(cl(v[2]) for v in S.values());print(r,t,len(S),'multi',m,'min',min(v[1] for v in S.values()),{k:round(100*v/len(S),2) for k,v in c.items()})
    S=R[r]['RAP_pmmoderate'][0];a=[v[1] for v in S.values() if cl(v[2])=='ts'];b=[v[1] for v in S.values() if cl(v[2])=='tv'];print('  medians',st.median(a),st.median(b),'p',mannwhitneyu(a,b).pvalue,'AUC',round(mannwhitneyu(a,b).statistic/len(a)/len(b),3), 'share tv QUAL>=200: ts',round(sum(x>=200 for x in a)/len(a),3),'tv',round(sum(x>=200 for x in b)/len(b),3),'counts tv>=200',sum(x>=200 for x in b))
for a,b in(('0.0','1.0'),('1.0','2.0'),('2.0','3.0'),('0.0','3.0')):
    nb={v[0] for t in('RAP_pmhigh','RAP_pmmoderate') for v in R[b][t][0].values()}
    allb=set().union(*[R[b][t][0].keys() for t in R[b]])
    for t in('RAP_pmhigh','RAP_pmmoderate'):
        A=R[a][t][0]; lost=[k for k in A if k not in R[b][t][0] and A[k][0] in nb]; other=[k for k in lost if k in allb]
        # QUAL of lost vs kept, class of lost
        L=[A[k][1] for k in lost];K=[A[k][1] for k in A if k in R[b][t][0]]
        print(a,b,t,'lost',len(lost),round(100*len(lost)/len(A),2),'present in another impact class of',b,len(other),'lost QUAL med',st.median(L),'kept',st.median(K),'ts share lost',round(sum(cl(A[k][2])=='ts' for k in lost)/len(lost),3))
        gone=[k for k in lost if k not in allb]; 
        print('    samples losing most:',collections.Counter(A[k][0] for k in gone).most_common(5))
