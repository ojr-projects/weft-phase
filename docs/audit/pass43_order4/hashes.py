import json,hashlib,os,glob,subprocess
r=json.load(open('results/tol_exp_a_order4_run_receipt.json'))
h=lambda p:hashlib.sha256(open(p,'rb').read()).hexdigest()
for k,d in (('checkpoint_files_sha256','results/tol_exp_a_order4_checkpoints'),('evidence_files_sha256','results/order4_evidence')):
    m=r[k]; on=set(os.listdir(d)); print(k,len(m),'match',sum(h(f'{d}/{f}')==s for f,s in m.items()),'extra',on-set(m),'missing',set(m)-on)
files=subprocess.check_output(['git','ls-files'],text=True).splitlines()
for f,s in r['code_hashes'].items():
    c=[p for p in files if p.endswith('/'+f) or p==f]
    for p in c: print(p, h(p)==s, end=' '); 
    for p in c:
        for rev in ('8bb2ae6','bf994f1','61e92ce','9469830'):
            b=subprocess.run(['git','show',f'{rev}:{p}'],capture_output=True).stdout
            if hashlib.sha256(b).hexdigest()!=s: print('DIFF at',rev,end=' ')
    print()
for p in glob.glob('**/*_core*.so',recursive=True): print(p,h(p),os.path.getmtime(p))
for f,s in r['input_hashes'].items():
    c=glob.glob(f'**/{f}',recursive=True); print(f,[(p,h(p)==s) for p in c])
