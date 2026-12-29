import json,sys,glob
def walk(o,p=''):
    if isinstance(o,dict):
        for k,v in o.items(): yield from walk(v,p+'.'+str(k))
    elif isinstance(o,list):
        yield p,len(o),(type(o[0]).__name__ if o else '')
        for v in o[:1]: yield from walk(v,p+'[]')
for f in sys.argv[1:]:
    d=json.load(open(f)); r=sorted({(n,p,t) for p,n,t in walk(d)},reverse=True)[:12]; print(f); [print('  ',x) for x in r]
