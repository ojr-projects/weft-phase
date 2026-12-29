# all rows tuned to q_hat=.254 (the real ratio). share the rule measures when the signal is 100% artefact
import numpy as np
from scipy.optimize import brentq
def m(cls):
    w,q=np.array(cls).T; c=w*q*q; s=w*q*(1-q); C=2*(c*(1-q)).sum()/c.sum(); S=(s*(1-2*q)).sum()/s.sum(); qh=c.sum()/(w*q).sum(); return qh,C,S,2*(1-qh)*(C-S)/C
if __name__=="__main__":
    print("hom",m([(1,.254)]))
    for hi in(.35,.5,.7,.9):
        for lo in(.02,.05,.1,.2):
            f=lambda w:m([(1-w,lo),(w,hi)])[0]-.254
            if f(1e-9)*f(1-1e-9)<0:
                w=brentq(f,1e-9,1-1e-9) if f(1e-9)<0 else None
                qh,C,S,s=m([(1-w,lo),(w,hi)]); print(f"lo {lo} hi {hi} frac_hi {w:.3f} conc slope {C:.2f}g measured share {s:.2f} -> 0.50 limit admits true share {min(1,.5/s):.2f}; frac of concordant from hi class {w*hi*hi/(w*hi*hi+(1-w)*lo*lo):.2f}")
