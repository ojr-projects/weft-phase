import json,sys,math
from pathlib import Path
W=Path("/tmp/claude-1000/s/540458332330/scratchpad/audit42d/syn"); tot=0
VOL={"elapsed_sec","generated_utc","peak_rss_gb_decimal","runner_version","authorization","frozen_spec","crash_rule","checkpoint_files_sha256","input_validation","pipeline_version"}
def walk(a,b,p,o):
    if isinstance(a,dict) and isinstance(b,dict):
        for k in a:
            if k in VOL: continue
            if k not in b: o["missing_in_new"].append(p+"/"+k); continue
            walk(a[k],b[k],p+"/"+str(k),o)
        for k in b:
            if k not in a and k not in VOL: o["added"].add(k)
    elif isinstance(a,list) and isinstance(b,list) and len(a)==len(b):
        for i,(x,y) in enumerate(zip(a,b)): walk(x,y,f"{p}[{i}]",o)
    else:
        o["n"]+=1
        if not(a==b or (isinstance(a,float) and isinstance(b,float) and math.isnan(a) and math.isnan(b))): o["diff"].append((p,a,b))
for d in sorted(W.iterdir()):
    if not (d/"new/out.json").exists() or not (d/"old/out.json").exists(): continue
    a=json.load(open(d/"old/out.json")); b=json.load(open(d/"new/out.json"))
    o=dict(n=0,diff=[],missing_in_new=[],added=set()); walk(a,b,"",o)
    print("==",d.name,"OLD",a["verdict"]["verdict"],a["verdict"]["sub_label"],"NEW",b["verdict"]["verdict"],b["verdict"]["sub_label"],"leaves",o["n"],"diffs",len(o["diff"]),"missing",o["missing_in_new"][:5])
    for p,x,y in o["diff"]:
        if "summary_text" in p or "caveat" in p or "reading_rule" in p: print("   text:",p); continue
        print("   ",p,str(x)[:120],"->",str(y)[:120])
    print("    conflicts:",[(c["source"],c["category"]) for c in b["non_gating_conflicts"]])
    print("    ",b["verdict"]["summary_text"])
print(sorted(o["added"]))
