import numpy as np
z=np.load("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/dev_border_strata.npz")
for k in z.files:
    if "center" in k: print(k,"not opened");continue
    a=z[k]; print(k,a.dtype,a.shape,a[:8].tolist() if a.ndim else a)
