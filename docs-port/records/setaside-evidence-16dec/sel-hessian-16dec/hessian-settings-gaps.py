import json
R=json.load(open("hess-R.json")); P=json.loads(open("hess-port.json").read().replace("NaN",'"NA"'))
def fv(x): return [float('nan') if z=="NA" else float(z) for z in (x if isinstance(x,list) else [x])]
sets=["r4","r6","r8","r10","r12","r16","calculus"]
keyel={"S_beta_small":("se.delta",1),"S_step_fe":("se.delta",1),"S_step3":("se.delta",1),"S_step_mods":("se.delta",1),"S_negexp":("se",0),"S_hn_less":("se",0),"S_step4":("se",0),"S_ex14_hn":("se",0),"S_k3_hn":("se",0),"prec":("se",0)}
print("case element | rel gap R vs port at the SAME setting: "+" ".join(f"{s:>9s}" for s in sets))
out={}
for cn,(q,i) in keyel.items():
    g=[]
    for s in sets:
        a=fv(R[f"{cn}|{s}"][q])[i]; b=fv(P[f"{cn}|{s}"][q])[i]
        g.append(abs(a-b)/abs(a) if a==a and b==b and a else float('nan'))
    out[cn]=g
    print(f"{cn:13s} {q}[{i+1}] "+" ".join(f"{x:9.2e}" for x in g))
json.dump(out,open("hess-gaps.json","w"))
