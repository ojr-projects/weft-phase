# population (expected-score) bias of the F0 slope when truth is not the fitted nuisance model. No sampling noise.
from common1 import *
import exp_a_blind_null_calibration as N
from scipy.special import expit
seq,e4,tid=tiles();rng=np.random.default_rng(5)
K=burdens(len(seq),np.random.default_rng(2)).astype(float);print("events",K.sum())
sub=np.sort(rng.choice(len(seq),12000,False))
grid,pi=W.build_choice_lab_projectors();f0=grid.f0_index
we={7:pi[7]["w_eff"][:,[f0]],10:pi[10]["w_eff"][:,[f0]]}
X11=[];X17=[];Z=[];Z10=[];E1=[];NL=[];RC=[];E31=[];sz=[]
offs=np.arange(-15,16)
for u in sub:
    ft=W.compute_tile_features(seq[u],e4[u],pwm15,we);ic=ft["idx_cand"];code=seq[u]&7;c=73+ic
    win=code[c[:,None]+np.arange(-73,74)];soft=((seq[u]>>3)&1)[c[:,None]+np.arange(-73,74)]
    w31=win[:,58:89];pp=pw31[np.arange(31)[None],w31]
    m15=pp[:,8:23].sum(1);msh=pp[:,[5,6,7,23,24,25]].sum(1)
    pal=np.column_stack([pp[:,15]]+[pp[:,15-d]+pp[:,15+d] for d in range(1,11)])
    gc=((win==1)|(win==2));g=gc.mean(1)-.5;gl=gc[:,19:69].mean(1);gr=gc[:,78:128].mean(1);sf=soft.mean(1)
    d3=N._distinct_3mers_batch(win)/64
    X17.append(np.column_stack([pal,g,g*g,g**3,d3,sf,abs(gl-gr)]).astype(np.float32))
    X11.append(ft["X_nuis"].astype(np.float32));Z.append(ft["Z_by_mask"][7][:,0]);Z10.append(ft["Z_by_mask"][10][:,0])
    E1.append(m15+msh);E31.append(pp.sum(1));sz.append(len(ic))
    cg=lambda a,b:((w31[:,15-a]==1)&(w31[:,15+a]==2))
    NL.append(np.column_stack([m15,.65*cg(6,0)+.55*cg(7,0)+.40*(((w31[:,11]==1)|(w31[:,11]==2))&((w31[:,19]==1)|(w31[:,19]==2)))]))
    RC.append(-4*((gl-.52)**2+(gr-.52)**2)-1.8*sf+.6*d3)
sz=np.array(sz);st=np.r_[0,np.cumsum(sz)[:-1]];tl=np.repeat(np.arange(len(sz)),sz);k=K[sub]
X11=np.vstack(X11);X17=np.vstack(X17);Z=np.concatenate(Z);Z10=np.concatenate(Z10);E1=np.concatenate(E1);E31=np.concatenate(E31);NL=np.vstack(NL);RC=np.concatenate(RC);RC-=RC.mean()
mz=(NL[:,0]-NL[:,0].mean())/NL[:,0].std();nl=.7*np.tanh(.8*mz)+.25*(mz*mz-1)+NL[:,1]
print("cands",len(Z),time.process_time())
def sm(eta):
    mx=np.maximum.reduceat(eta,st);q=np.exp(eta-mx[tl]);return q/np.add.reduceat(q,st)[tl]
zd=Z-(np.add.reduceat(Z,st)/sz)[tl];sd=math.sqrt((zd**2).sum()/(sz-1).sum())
blk=(tid[sub]//200);ub,bi=np.unique(blk,return_inverse=True)
def fit(P,X,zz):
    A=np.column_stack([X,zz]).astype(np.float64);A=(A-A.mean(0))/A.std(0);sc=zz.std();th=np.zeros(A.shape[1]);w=k[tl]
    for it in range(30):
        p=sm(A@th);r=w*(P-p);gd=A.T@r;mu=np.add.reduceat(p[:,None]*A,st,axis=0);H=np.zeros((A.shape[1],)*2)
        H=(A*(w*p)[:,None]).T@A-(mu*k[:,None]).T@mu
        d=np.linalg.solve(H+1e-9*np.eye(len(H)),gd);ob=lambda t:float((w*P)@np.log(np.maximum(sm(A@t),1e-300)))
        a=1.;o0=ob(th)
        while a>1e-6 and ob(th+a*d)<o0-1e-9*abs(o0):a/=2
        th+=a*d
        if abs(a*d).max()<1e-7:break
    if it==29:print('  NOT CONVERGED',abs(d).max())
    U=np.add.reduceat(r[:,None]*A,st,axis=0);UB=np.zeros((len(ub),A.shape[1]));np.add.at(UB,bi,U);Hi=np.linalg.inv(H);C=Hi@(UB.T@UB)@Hi
    b=th[-1]/sc;info=1/Hi[-1,-1]*sc**2/k.sum()
    return b*sd,math.sqrt(C[-1,-1])/sc*sd,info,b
truth={"S1 motif+shoulder (Order 2 S1, no recov)":sm(E1),
 "S1 + recovery g=1.0":None,"S2 nonlin .8 + recovery 1.25":None,"S2 nonlin only":sm(E1+.8*nl),"31-bp published profile":sm(E31),
 "builder eta0 (control)":sm(X11.astype(float)@W.TRUE_NUIS_BETA)}
def rec(p,g):
    q=p*expit(1.25+.65*g*RC)**2;return q/np.add.reduceat(q,st)[tl]
truth["S1 + recovery g=1.0"]=rec(sm(E1),1.);truth["S2 nonlin .8 + recovery 1.25"]=rec(sm(E1+.8*nl),1.25)
print("sd",sd)
out={}
for n,P in truth.items():
  for dn,X in((("X11 (Order3 design)",X11),) if n.startswith("S1") else (("X17 (Order2 design)",X17),("X11 (Order3 design)",X11))):
    for mr,zz in((7,Z),(10,Z10)):
      b,se,inf,_b=fit(P,X,zz)
      f=lambda NN,D:_b*math.sqrt(inf*NN/D)
      print(f"{n:42s}{dn} ±{mr} OR-bias {math.exp(b):.5f} (tile-sample se {se:.5f}) info/ev {inf:.5f} | E[z] at 870ev,DEFF2.3 {f(870,2.3):+.2f}; 153424ev DEFF1 {f(153424,1):+.2f}, DEFF1.5 {f(153424,1.5):+.2f}",flush=True)
      out[f"{n}|{dn}|{mr}"]=dict(b_std=b,se=se,info=inf,z870=f(870,2.3),z153=f(153424,1.5))
json.dump(out,open(S+"bias.json","w"),indent=1)
