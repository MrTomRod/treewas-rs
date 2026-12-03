import json, statistics as st, os
R = json.load(open(os.path.join(os.path.dirname(__file__), "..", "results.json")))
order = [("example","example (100 x 10,006 raw)"),("s100x10k","100 x 10k"),("s200x50k","200 x 50k"),("s500x100k","500 x 100k"),("na500x100k","500 x 100k, 2% NA"),
         ("c500x100k","500 x 100k, continuous"),("s1000x100k","1000 x 100k"),("s2000x200k","2000 x 200k"),("s5000x500k","5000 x 500k")]
def med(tags, ds, key):
    xs = [R[ds]["R"][t][key] if key != "tw" else float(R[ds]["R"][t]["bench"]["treeWAS_elapsed_s"]) for t in tags if t in R[ds].get("R", {})]
    return st.median(xs) if xs else None
def f(x, d=1): return "-" if x is None else f"{x:.{d}f}"
def gb(mb): return "-" if mb is None else f"{mb/1024:.1f} GB" if mb >= 1024 else f"{mb:.0f} MB"
cfg = {  # dataset: (default tags, tuned tags, tuned chunk)
 "example": (["r_1","r_2","r_3"], ["rc1000_1","rc1000_2","rc1000_3"], 1000),
 "s100x10k": (["r_1","r_2","r_3"], ["rc1000_1","rc1000_2","rc1000_3"], 1000),
 "s200x50k": (["r_1","r_2","r_3"], ["rc5000_1","rc5000_2","rc5000_3"], 5000),
 "s500x100k": ([], ["r_chunk10000"], 10000), "na500x100k": ([], ["r_chunk10000"], 10000), "c500x100k": ([], ["r_chunk10000"], 10000),
 "s1000x100k": ([], ["r_chunk"], 10000), "s2000x200k": ([], [], None), "s5000x500k": ([], [], None)}
print("| dataset | loci analysed (Rust / R) | simulated loci | R default: treeWAS() s | R default: whole proc s | R default: peak RSS | R chunked: treeWAS() s | R chunked: whole s | R chunked: peak RSS | Rust 1 thr: wall s | Rust 1 thr: RSS | Rust 16 thr: wall s | Rust 16 thr: RSS | speed-up vs R default (1 / 16 thr) | speed-up vs R chunked (1 / 16 thr) |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for ds, label in order:
    d = R[ds]; n1, n16 = d["native1"], d["native16"]; dt, tt, ch = cfg[ds]
    rl = None
    for t in (dt + tt): 
        if t in d.get("R", {}) and d["R"][t]["bench"].get("loci_analysed"): rl = d["R"][t]["bench"]["loci_analysed"]
    dtw, dwh, drss = med(dt, ds, "tw"), med(dt, ds, "whole"), (max(d["R"][t]["rss_mb"] for t in dt) if dt else None)
    ctw, cwh, crss = med(tt, ds, "tw"), med(tt, ds, "whole"), (max(d["R"][t]["rss_mb"] for t in tt) if tt else None)
    w1, w16 = n1["wall_med"], n16["wall_med"]
    sp = lambda r: "-" if r is None else f"{r/w1:.0f}x / {r/w16:.0f}x"
    print(f"| {label} | {n16['loci']} / {rl or '-'} | {n16['sim']} | {f(dtw)} | {f(dwh)} | {gb(drss)} | {f(ctw)}{f' (chunk {ch})' if ctw else ''} | {f(cwh)} | {gb(crss)} | {f(w1,2)} | {gb(n1['rss_mb'])} | {f(w16,2)} | {gb(n16['rss_mb'])} | {sp(dwh)} | {sp(cwh)} |")
print()
print("| dataset | Rust 1 thr: read / compute (s) | Rust 16 thr: read / compute (s) | compute-only speed-up 1->16 thr | reference-r, 16 thr (s) |")
print("|---|---|---|---|---|")
for ds, label in order:
    d = R[ds]; t1, t16 = d["native1"]["timings"], d["native16"]["timings"]
    c1 = sum(v for k, v in t1.items() if k != "read"); c16 = sum(v for k, v in t16.items() if k != "read")
    print(f"| {label} | {t1['read']:.2f} / {c1:.2f} | {t16['read']:.2f} / {c16:.2f} | {c1/c16:.1f}x | {d['refr16']['wall_med']:.2f} |")
