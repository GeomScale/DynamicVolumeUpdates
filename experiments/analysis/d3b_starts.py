import csv, math, re, statistics as st
from collections import defaultdict
COLS="case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,log_rho_exact".split(",")
R=[dict(zip(COLS,r)) for r in csv.reader(open("d3b_starts.csv"))]
V3=[dict(zip(COLS,r)) for r in csv.reader(open("../pc_v3/v3_all.csv"))]
cases={r["case"] for r in R}
base=defaultdict(list)
for r in V3:
    if r["case"] in cases and r["params"]=="eps=0.1;Np=500;kp=3;chains=4;target=pilot": base[r["case"]].append(r)
def var(p):
    fr="fresh" if "start=fresh" in p else "warm"; return fr+("+tau0=3" if "tau0" in p else "+ESS")
G=defaultdict(list)
for r in R: G[var(r["params"])].append(r)
for c,rs in base.items(): G["warm+ESS (v3 PC)"]+=rs
medsteps={c: st.median(float(r["steps"]) for r in rs) for c,rs in base.items()}
medrefl={c: st.median(float(r["reflections"]) for r in rs) for c,rs in base.items()}
print(f"{'variant':18} {'n':>5} {'mean err':>9} {'rms/eps':>8} {'|e|>2eps':>8} {'steps/base med':>15} {'refl/base med':>14} {'fails':>5}")
for v,rs in G.items():
    e=[float(r["log_rho_hat"])-float(r["log_rho_exact"]) for r in rs]
    sr=[float(r["steps"])/medsteps[r["case"]] for r in rs if r["case"] in medsteps]
    rr=[float(r["reflections"])/medrefl[r["case"]] for r in rs if r["case"] in medrefl]
    print(f"{v:18} {len(e):5} {st.mean(e):+9.4f} {math.sqrt(st.mean([x*x for x in e]))/0.1:8.2f} {sum(abs(x)>0.2 for x in e)/len(e):8.3f} {st.median(sr):15.2f} {st.median(rr):14.2f} {sum(float(r['failures']) for r in rs):5.0f}")
print("base seeds per case:", sorted({len(v) for v in base.values()}))
# by family for tau0 variants
print("\nrms/eps by family (warm+tau0 | fresh+tau0 | fresh+ESS):")
for fam in ("cube_e1","cube_diag","cubeill_diag","simplex","simplexill"):
    out=[]
    for v in ("warm+tau0=3","fresh+tau0=3","fresh+ESS"):
        e=[float(r["log_rho_hat"])-float(r["log_rho_exact"]) for r in G[v] if re.match(fam+"_d",r["case"])]
        out.append(f"{math.sqrt(st.mean([x*x for x in e]))/0.1:.2f}")
    print(f"  {fam:14} "+"  ".join(out))
print("\nrms/eps by d (warm+tau0 | fresh+tau0 | fresh+ESS):")
for d in (10,20,50,100,200):
    out=[]
    for v in ("warm+tau0=3","fresh+tau0=3","fresh+ESS"):
        e=[float(r["log_rho_hat"])-float(r["log_rho_exact"]) for r in G[v] if f"_d{d}_" in r["case"]]
        out.append(f"{math.sqrt(st.mean([x*x for x in e]))/0.1:.2f}")
    print(f"  d={d:<4} "+"  ".join(out))
