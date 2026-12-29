exec(open('h1.py').read().split('print("columns')[0])
for a in (dict(G=24,tau=.5,nr=1),dict(G=24,tau=.5,nr=1,unb=1.),dict(G=24,tau=.5,nr=1,unb=2.),dict(G=24,tau=.5,nr=1,unb=3.)):
    print("NULL R=1500",a,run(mu=0,S=1000,B=200,R=1500,**a),flush=True)
