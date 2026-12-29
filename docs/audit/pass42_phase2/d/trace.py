import sys,os,runpy
root=sys.argv[1]; opened=set()
def h(ev,a):
    if ev=="open" and isinstance(a[0],(str,bytes)) or ev=="open" and hasattr(a[0],"__fspath__"):
        p=os.path.abspath(os.fsdecode(a[0])); 
        if p.startswith(root) and "/syn/" not in p: opened.add((p[len(root)+1:],str(a[1])))
sys.addaudithook(h); sys.argv=sys.argv[2:]; sys.path.insert(0,os.path.dirname(sys.argv[0]))
try: runpy.run_path(sys.argv[0],run_name="__main__")
except SystemExit as e: print("rc",e.code)
finally:
    m=sorted({os.path.abspath(x.__file__)[len(root)+1:] for x in list(sys.modules.values()) if getattr(x,"__file__",None) and os.path.abspath(x.__file__).startswith(root)})
    print("MODULES",*m,sep="\n  "); print("OPENED",*sorted(opened),sep="\n  ")
