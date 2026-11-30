import csv, math, statistics as st, sys, re
from collections import defaultdict
COLS="case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,log_rho_exact".split(",")
def rows(fns):
    out={}
    for fn in fns:
        for r in csv.reader(open(fn)):
            r=dict(zip(COLS,r))
            if r["method"]!="hybrid": continue
            out[(r["case"],r["params"],r["seed"])]=r
    return out
v2=rows([f"pc_v2/v2_{n}.csv" for n in "calib xrho fixedgeom d500 d1000 vertex1000".split()])
v3=rows(["pc_v3/v3_all.csv"])
keys=[k for k in v3 if k in v2]
print("v3 rows",len(v3),"paired with v2",len(keys),"v3 only",len([k for k in v3 if k not in v2]))
def f(x):
    try: return float(x)
    except: return float('nan')
cells=defaultdict(list)
for k in keys: cells[(k[0],k[1])].append(k)
eps_of=lambda p: float(re.search(r"eps=([0-9.]+)",p).group(1))
# per-eps aggregate
agg=defaultdict(lambda: defaultdict(list))
diffs=[]
for (c,p),ks in cells.items():
    e=eps_of(p)
    ex=f(v2[ks[0]]["log_rho_exact"])
    for v,tag in ((v2,"v2"),(v3,"v3")):
        errs=[f(v[k]["log_rho_hat"])-ex for k in ks]
        agg[(e,tag)]["err"]+=errs
        agg[(e,tag)]["t"]+=[f(v[k]["time_s"]) for k in ks]
        agg[(e,tag)]["steps"]+=[f(v[k]["steps"]) for k in ks]
        agg[(e,tag)]["lev"]+=[f(v[k]["levels"]) for k in ks]
        agg[(e,tag)]["fail"]+=[f(v[k]["failures"]) for k in ks]
    for k in ks:
        diffs.append((e, f(v3[k]["steps"])/max(1,f(v2[k]["steps"])), f(v3[k]["time_s"])/max(1e-9,f(v2[k]["time_s"])), f(v3[k]["levels"])-f(v2[k]["levels"]), c,p,k[2]))
print(f"{'eps':>5} {'ver':>3} {'n':>5} {'mean err':>9} {'rms err':>8} {'rms/eps':>7} {'|err|>2eps':>10} {'med t':>8} {'tot t h':>8} {'med steps':>10} {'mean lev':>8} {'fails':>5}")
for e in sorted({k[0] for k in agg}):
    for tag in ("v2","v3"):
        a=agg[(e,tag)]; er=[x for x in a["err"] if not math.isnan(x)]
        rms=math.sqrt(st.mean([x*x for x in er]))
        print(f"{e:5} {tag:>3} {len(er):5} {st.mean(er):+9.4f} {rms:8.4f} {rms/e:7.2f} {sum(abs(x)>2*e for x in er)/len(er):10.3f} {st.median(a['t']):8.1f} {sum(a['t'])/3600:8.2f} {st.median(a['steps']):10.0f} {st.mean(a['lev']):8.2f} {sum(a['fail']):5.0f}")
print()
for e in sorted({d[0] for d in diffs}):
    dd=[d for d in diffs if d[0]==e]
    sr=sorted(d[1] for d in dd); tr=sorted(d[2] for d in dd)
    q=lambda s,p: s[int(p*(len(s)-1))]
    print(f"eps={e}: steps v3/v2 quartiles {q(sr,.1):.2f} {q(sr,.25):.2f} {q(sr,.5):.2f} {q(sr,.75):.2f} {q(sr,.9):.2f}; time ratio median {q(tr,.5):.2f}; levels changed {sum(d[3]!=0 for d in dd)}/{len(dd)} (mean {st.mean(d[3] for d in dd):+.2f})")
print("\nby eps x rho (exact cases):")
br=defaultdict(lambda: defaultdict(list))
for (c,p),ks in cells.items():
    m=re.search(r"_r(1e-\d+)",c)
    if not m: continue
    for v,tag in ((v2,"v2"),(v3,"v3")):
        br[(eps_of(p),m.group(1),tag)]["e"]+= [f(v[k]["log_rho_hat"])-f(v[k]["log_rho_exact"]) for k in ks]
for key in sorted({(a,b) for a,b,_ in br}, key=lambda x:(x[0],-float(x[1]))):
    s=" ".join(f"{t}: n={len(br[key+(t,)]['e'])} mean {st.mean(br[key+(t,)]['e']):+.4f} sd {st.stdev(br[key+(t,)]['e']):.4f}" for t in ("v2","v3"))
    print(f"eps={key[0]} rho={key[1]}  {s}")
print("\nunpaired v3 rows:")
for k in v3:
    if k not in v2: pass
import collections
print(collections.Counter((k[0][:30],k[1]) for k in v3 if k not in v2).most_common(10))
