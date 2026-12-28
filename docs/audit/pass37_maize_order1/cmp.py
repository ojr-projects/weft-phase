import json
a=json.load(open('neff_committed.json')); b=json.load(open('src/results/tol_exp_a_blind_neff_info.json')); n=[0,0]
def d(x,y,p=''):
    if isinstance(x,dict) and isinstance(y,dict):
        for k in sorted(set(x)|set(y)): d(x.get(k),y.get(k),p+'/'+str(k))
    elif isinstance(x,list) and isinstance(y,list) and len(x)==len(y):
        for i,(u,v) in enumerate(zip(x,y)): d(u,v,p+f'/{i}')
    else:
        n[0]+=1
        if x!=y:
            n[1]+=1
            if n[1]<=25: print(p,str(x)[:60],str(y)[:60])
d(a,b); print('leaves',n[0],'different',n[1])
