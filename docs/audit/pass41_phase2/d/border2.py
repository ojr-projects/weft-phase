import border as B,math,sys,numpy as np,multiprocessing as mp
l=math.log
A=((.957,.02,.02),(.043,.5,.5)); D=((.892,.10,.10),(.108,.5,.5)); H=((.99,.02,.02),(.01,.9,.9))
from het2 import m
for n,c in(("A",A),("D",D)): print(n,m([(x[0],x[1]) for x in c]))
SC=[]
for n,c in(("D lo .10 hi .5",D),("A lo .02 hi .5",A)):
    for t,kw in(("null tilt .03",dict(gL=.03,gR=.03)),("null tilt .06",dict(gL=.06,gR=.06)),("true 1.01+tilt .03",dict(b=l(1.01),gL=.03,gR=.03)),("true 1.02+tilt .03",dict(b=l(1.02),gL=.03,gR=.03)),("true 1.05",dict(b=l(1.05)))): SC.append((n+" | "+t,dict(kw,qs=c)))
if __name__=="__main__":
    with mp.Pool(4) as P:
        for i,(nm,kw) in enumerate(SC):
            o=P.map(B.one,[(kw,7*10**6+10**5*i+k) for k in range(40)]); st=[x[0] for x in o]; a=np.array([x[1:5] for x in o])
            print(f"{nm:40s} PASS {st.count('PASS_BORDER'):2d}/40 rawOR {a[:,0].mean():.4f} corrOR {a[:,1].mean():.4f} share {np.median(a[:,2]):.2f} q_hat {a[:,3].mean():.3f}",flush=True)
