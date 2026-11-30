import csv, math, re, statistics as st
from collections import defaultdict
COLS="case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,log_rho_exact".split(",")
R=[dict(zip(COLS,r)) for r in csv.reader(open("d4_growbox.csv"))]
V3=[dict(zip(COLS,r)) for r in csv.reader(open("../pc_v3/v3_all.csv")) ]
G=defaultdict(list)
for r in R: G[r["case"]].append(r)
def line(c,rs):
    e=[float(r["log_rho_hat"])-float(r["log_rho_exact"]) for r in rs]
    L=-float(rs[0]["log_rho_exact"])
    return f"{c:24} n={len(e):3} log(1/rho)={L:7.2f} mean {st.mean(e):+.4f} rms/eps {math.sqrt(st.mean([x*x for x in e]))/0.1:.2f} lev {st.mean(float(r['levels']) for r in rs):5.1f} med refl {st.median(float(r['reflections']) for r in rs):.3g} med t {st.median(float(r['time_s']) for r in rs):.1f}s"
for lam in ("0.5","0.1"):
    print(f"fixed lambda={lam}:")
    for d in (10,20,50,100,200): c=f"growbox_l{lam}_d{d}.txt"; print(" ",line(c,G[c]))
print("fixed rho:")
for rho in ("1e-01","1e-03","1e-06","1e-10"):
    for d in (10,20,50,100,200): c=f"growbox_d{d}_r{rho}.txt"; print(" ",line(c,G[c]))
e=[float(r["log_rho_hat"])-float(r["log_rho_exact"]) for r in R]
print("all growbox: n",len(e),"mean %+.4f rms/eps %.2f |e|>0.2 %.3f"%(st.mean(e),math.sqrt(st.mean([x*x for x in e]))/0.1,sum(abs(x)>.2 for x in e)/len(e)))
