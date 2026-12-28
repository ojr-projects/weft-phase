import numpy as np
C='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/'
z=np.load(C+'dev_events_common_contract.npz',allow_pickle=True)
for k in z.files: print(k,z[k].shape,z[k].dtype, z[k] if z[k].size<45 else '')
