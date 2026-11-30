import csv, glob, os, re, statistics as st
from collections import defaultdict
T=defaultdict(lambda: defaultdict(list))
for fn in glob.glob("tau/*.csv"):
    m=re.match(r"(.+)_d(\d+)_r.*_s(\d)\.csv",os.path.basename(fn)); fam,d=m.group(1),int(m.group(2))
    rows=[list(map(float,r[:9])) for r in csv.reader(open(fn))]
    for r in rows:
        T[(fam,d)]["bm"].append(r[7]); T[(fam,d)]["gey"].append(r[8]); T[(fam,d)]["btw"].append(r[6])
    T[(fam,d)]["maxgey"].append(max(r[8] for r in rows))
    T[(fam,d)]["last"].append(rows[-1][8])
fams=sorted({k[0] for k in T}); ds=sorted({k[1] for k in T})
print("median Geyer tau over levels and 2 seeds (max over levels in brackets)")
print("family".ljust(14)+"".join(f"{'d='+str(d):>14}" for d in ds))
for f in fams:
    print(f.ljust(14)+"".join(f"{st.median(T[(f,d)]['gey']):7.2f} [{max(T[(f,d)]['maxgey']):4.1f}]" for d in ds))
print("\nratio Geyer / batch means (median), between-chain / Geyer (median)")
for f in fams:
    print(f.ljust(14)+"".join(f"{st.median([g/b for g,b in zip(T[(f,d)]['gey'],T[(f,d)]['bm'])]):6.2f} {st.median([b/g for g,b in zip(T[(f,d)]['gey'],T[(f,d)]['btw'])]):5.2f}  " for d in ds))
