import sys,json,glob,os,hashlib
for p in ('rust/corduroy-py/python','investigations/tree_of_life','.'): sys.path.insert(0,p)
import exp_a_order4_pipeline as pipe, exp_a_order4_runner as run
from pathlib import Path
J=json.load(open('results/tol_exp_a_order4_real_dev.json')); E=Path('results/order4_evidence')
bad=n=0
def cmp(a,b,path=''):
    global bad,n
    if isinstance(a,dict) and isinstance(b,dict):
        for k in set(a)&set(b): cmp(a[k],b[k],path+'/'+str(k))
        for k in set(a)^set(b): miss.add((path+'/'+str(k)).split('/',2)[-1])
    elif isinstance(a,(list,tuple)) and isinstance(b,(list,tuple)):
        if len(a)!=len(b): bad+=1; print('len',path); return
        for i,(x,y) in enumerate(zip(a,b)): cmp(x,y,path+f'[{i}]')
    else:
        n+=1
        if a!=b and not (isinstance(a,float) and a!=a): bad+=1; print('DIFF',path,a,b)
miss=set(); g={}
for k,v in J['primary_results_by_mask'].items():
    g[k]=json.loads(json.dumps(pipe.recompute_gates_from_evidence_npz(E/f'mask_{k}.npz'),default=lambda o:o.item() if hasattr(o,'item') else str(o))); cmp(g[k],v,k)
s={}
for k,v in J['secondary_endpoints'].items():
    s[k]=json.loads(json.dumps(pipe.recompute_gates_from_evidence_npz(E/f'endpoint_{k}_pm10.npz'),default=lambda o:o.item() if hasattr(o,'item') else str(o))); cmp(s[k],v['gate_results'],k)
print('fields',n,'bad',bad,'one-sided keys',sorted(miss)[:30])
v=pipe.compute_order4_verdict(g['pm10'],sensitivity_mask_results={k:x for k,x in g.items() if k!='pm10'},secondary_endpoint_results=s)
d=json.loads(json.dumps(v.to_dict())); print(d['verdict'],d['sub_label'],d['reason_codes'],d['meets_or_min_1p05'])
ref=[x for x in J.values() if isinstance(x,dict) and 'sub_label' in x]; print('verdict blocks',len(ref),[r==d for r in ref])
# repeat run must be refused: isolated COPY of the receipt
import tempfile,shutil
t=Path(sys.argv[1])/'receipt_copy.json'; shutil.copy(run.CANONICAL_RECEIPT_PATH,t); h=hashlib.sha256(t.read_bytes()).hexdigest()
L=json.load(open(t)); info={k:L.get(k) for k in('lock_path','lock_sha256','authorized_by','pre_registration_pass','code_hashes','input_hashes')}
info.update(canonical_masks=[10],canonical_n_boot=1,canonical_seed=1,canonical_nuis_dim=20)
try: run.create_atomic_started_receipt(t,info,checkpoint_dir=t.parent,out_json_path=t.parent/'x.json',mode_label='x'); print('NOT REFUSED')
except run.Order4RepeatRunError: print('repeat refused, copy unchanged',hashlib.sha256(t.read_bytes()).hexdigest()==h)
import hashlib
for a in ('CANONICAL_CACHE_DIR','CANONICAL_W22_FNA','CANONICAL_W22_REPORT'): print(a,getattr(run,a))
hh=lambda p:hashlib.sha256(open(p,'rb').read()).hexdigest()
for f,q in L['input_hashes'].items():
    p={'w22_fasta':run.CANONICAL_W22_FNA,'w22_assembly_report':run.CANONICAL_W22_REPORT,'tol_exp_a_blind_opportunity.json':run.CANONICAL_OPP_JSON}.get(f,Path(run.CANONICAL_CACHE_DIR)/f); print(f,hh(p)==q)
