import ast,sys
for f in ("runner","pipeline"):
    D=[]
    for s in("old","new"):
        t=ast.parse(open(f"{s}/investigations/tree_of_life/exp_a_order4_{f}.py").read()); d={}
        for n in ast.walk(t):
            if isinstance(n,(ast.FunctionDef,ast.ClassDef)) and n.body and isinstance(n.body[0],ast.Expr) and isinstance(getattr(n.body[0],"value",None),ast.Constant): n.body=n.body[1:] or [ast.Pass()]
        for n in t.body:
            if isinstance(n,(ast.FunctionDef,ast.ClassDef)): d[n.name]=ast.dump(n)
            elif isinstance(n,(ast.Assign,ast.AnnAssign)): d[ast.unparse(n.targets[0] if isinstance(n,ast.Assign) else n.target)]=ast.dump(n)
        D.append(d)
    a,b=D; print(f,"unchanged",sum(a.get(k)==v for k,v in b.items())); print("  changed",[k for k in b if k in a and a[k]!=b[k]]); print("  added",[k for k in b if k not in a]); print("  removed",[k for k in a if k not in b])
