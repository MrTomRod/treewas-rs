# Agreement of Rust native (16-thread run 1) with upstream R, and recovery of planted loci.
import os, json, re, csv, sys
B = os.path.join(os.path.dirname(__file__), "..")
def rust(ds):
    j = json.load(open(f"{B}/out/{ds}/native_t16_1/res/summary.json"))
    return {t: (j["tests"][t]["threshold"], set(j["tests"][t]["significant_loci"])) for t in j["tests"]}, set(j["combined_significant_loci"])
def rsig(path):
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        thr, loc = float(r["threshold"]), r["locus"]
        s = out.setdefault(r["test"], [thr, set()])
        if loc != "NA": s[1].add(loc)
    return out
def truth(ds):
    p = f"{B}/data/{ds}/truth.txt"
    return set(open(p).read().split()) if os.path.exists(p) else None
rows = []
for ds, rt in [("example", "r_1"), ("s100x10k", "r_1"), ("s200x50k", "r_1"), ("s200x50k", "rc5000_1"), ("s500x100k", "r_ml16"), ("s500x100k", "r_chunk10000"), ("na500x100k", "r_chunk10000"), ("c500x100k", "r_chunk10000"), ("s1000x100k", "r_chunk")]:
    p = f"{B}/out/{ds}/{rt}/r_sig.tsv"
    if not os.path.exists(p): continue
    rs, rcomb = rust(ds); r = rsig(p); tr = truth(ds)
    for t in ["terminal", "simultaneous", "subsequent"]:
        rthr, rset = rs[t]; Rthr, Rset = r[t]
        jac = len(rset & Rset) / max(1, len(rset | Rset))
        rows.append((ds, rt, t, f"{rthr:.4g}", f"{Rthr:.4g}", len(rset), len(Rset), len(rset & Rset),
                     (len(rset & tr), len(Rset & tr), len(tr)) if tr else None))
    rows.append((ds, rt, "any(combined)", "", "", len(rcomb), "", "", None))
print("| dataset | R run | test | Rust thr | R thr | Rust n_sig | R n_sig | shared | planted found (Rust, R, of) |\n|---|---|---|---|---|---|---|---|---|")
for r in rows: print("| " + " | ".join(str(x) for x in r) + " |")
