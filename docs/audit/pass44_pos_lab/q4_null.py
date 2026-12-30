"""Pass 44: size of the Q4 coherent-presence test with blocks (synthetic null)."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
s=int(sys.argv[1]); rng=np.random.default_rng(s); x=np.arange(-200,201,5.); k=np.exp(-.5*(np.arange(-60,61,5.)/17)**2)
sm=lambda:np.apply_along_axis(lambda v:np.convolve(v,k,'valid'),1,rng.normal(size=(40,x.size+k.size-1)))
c=u=0; R=100
for i in range(R):
    r=af.evaluate_q4_shl_deconvolution(af.PositioningProfiles(x,z_coh_blocks=sm()+1j*sm()),n_perm=99,n_boot=4,seed=i); c+=r.p_coh_present<=.05; u+=r.status in('IDENTIFIABLE_SHL','DYAD_CENTERED')
print('Q4 null seed',s,'p<=.05:',c,'positive status:',u,'of',R)
