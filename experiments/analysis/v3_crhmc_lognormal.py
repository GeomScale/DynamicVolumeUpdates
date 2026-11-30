import csv, math, statistics as st, re
from collections import defaultdict
COLS="case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,log_rho_exact".split(",")
def load(fns, pred):
    out={}
    for fn in fns:
        for r in csv.reader(open(fn)):
            r=dict(zip(COLS,r))
            if pred(r): out[(r["case"],r["seed"])]=r
    return out
cr=lambda r: r["method"]=="hybrid" and "crhmc" in r["params"]
v2=load(["pc_v2/v2_d500.csv","pc_v2/v2_d1000.csv"],cr); v3=load(["pc_v3/v3_all.csv"],cr)
print("crhmc v2",len(v2),"v3",len(v3), "params v2:", {r["params"] for r in v2.values()})
ks=[k for k in v3 if k in v2]
for tag,v in (("v2",v2),("v3",v3)):
    e=[float(v[k]["log_rho_hat"])-float(v[k]["log_rho_exact"]) for k in ks]
    print(tag,len(e),f"mean {st.mean(e):+.4f} rms {math.sqrt(st.mean([x*x for x in e])):.4f} tot time h {sum(float(v[k]['time_s']) for k in ks)/3600:.2f}")
for k in sorted(ks):
    print(k[0],k[1], f"{float(v2[k]['log_rho_hat'])-float(v2[k]['log_rho_exact']):+.3f} {float(v3[k]['log_rho_hat'])-float(v3[k]['log_rho_exact']):+.3f}  t {float(v2[k]['time_s']):.0f} {float(v3[k]['time_s']):.0f}")
print("missing in v3:", [k for k in v2 if k not in v3])
# lognormal check: mean of exp(err)-1 for eps=0.3 deep
a=load(["pc_v3/v3_all.csv"], lambda r: r["method"]=="hybrid" and "eps=0.3" in r["params"] and re.search("_r1e-(06|10)",r["case"]) is not None)
e=[float(r["log_rho_hat"])-float(r["log_rho_exact"]) for r in a.values()]
print(f"\neps=0.3 rho<=1e-6 (v3,n={len(e)}): mean log err {st.mean(e):+.4f}, -var/2 {-st.pvariance(e)/2:+.4f}, mean(rho_hat/rho)-1 {st.mean(math.exp(x) for x in e)-1:+.4f} (se {st.stdev(math.exp(x) for x in e)/math.sqrt(len(e)):.4f})")
