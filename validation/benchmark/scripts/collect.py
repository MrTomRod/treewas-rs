# Collects all runs under out/ into results.json + prints a markdown table / agreement table.
import os, re, json, glob, statistics as st, csv, sys
sys.path.insert(0, os.path.dirname(__file__)); from summ import parse
root = os.path.join(os.path.dirname(__file__), "..", "out")
def runs(ds, prefix): return sorted(glob.glob(f"{root}/{ds}/{prefix}"))
def bench(p):
    d = {}
    for l in open(p):
        m = re.match(r"BENCH (\S+) (.*)", l)
        if m: d[m.group(1)] = m.group(2)
    return d
def rust_info(dirp):
    p = parse(dirp + "/stderr.log"); t = open(dirp + "/stderr.log").read()
    tm = {k: float(v) for k, v in re.findall(r"(\w+(?:\.\w+)?) ([\d.]+)s", p["timings"] or "")}
    m = re.search(r"(\d+) individuals, (\d+) loci after cleaning", t)
    sim = re.search(r"scoring (\d+) simulated loci", t)
    p.update(timings_d=tm, loci=int(m.group(2)) if m else None, sim=int(sim.group(1)) if sim else None)
    return p
R = {}
for ds in sorted(os.listdir(root)):
    R[ds] = {}
    for key, pat in [("native16", "native_t16_*"), ("native1", "native_t1_*"), ("refr16", "refr_t16_*")]:
        rs = [rust_info(d) for d in runs(ds, pat)]
        if rs: R[ds][key] = dict(n=len(rs), wall=[r["wall"] for r in rs], wall_med=st.median([r["wall"] for r in rs]),
                                 rss_mb=max(r["rss_mb"] for r in rs), exit=[r["exit"] for r in rs], timings=rs[0]["timings_d"], loci=rs[0]["loci"], sim=rs[0]["sim"])
    for d in sorted(sorted(glob.glob(f"{root}/{ds}/r_*") + glob.glob(f"{root}/{ds}/rc*"))):
        tag = os.path.basename(d); p = parse(d + "/stderr.log") if os.path.exists(d + "/stderr.log") and "Maximum" in open(d + "/stderr.log").read() else None
        b = bench(d + "/stdout.log") if os.path.exists(d + "/stdout.log") else {}
        err = open(d + "/stderr.log").read() if os.path.exists(d + "/stderr.log") else ""
        R[ds].setdefault("R", {})[tag] = dict(whole=p["wall"] if p else None, rss_mb=p["rss_mb"] if p else None, exit=p["exit"] if p else None,
             cpu=p["cpu"] if p else None, bench=b, killed=("Killed" in err or "Exit status: 137" in err or "exit 137" in err or "Exit status: 9" in err), timeout=("Exit status: 124" in err),
             stdout_tail=(open(d+"/stdout.log").read().strip().splitlines() or [""])[-1][:100])
json.dump(R, open(os.path.join(root, "..", "results.json"), "w"), indent=1)
print(json.dumps(R, indent=1)[:6000])
