#!/usr/bin/env python3
"""Run the Rust CLI on every random case and compare with R (maintained from the review harness).

Usage: compare.py <cases_root> [<binary>]

For every case dir (made by gen_and_run.R, with r_upstream.json / r_reference.json):
  * upstream-r  vs upstream R   (r_upstream.json)
  * reference-r vs reference R  (r_reference.json)
  * native      vs reference R  (significant-set agreement, threshold ratio; native cannot match bit for bit)
Prints a table by profile.  Classification of an R-mode comparison:
  identical        every score, threshold, p-value, significant set, combined set, n.subs equal (rel tol 1e-9)
  p-ties           scores/thresholds/sets equal, only p-values differ (tied scores: last-bit noise decides, see docs)
  mismatch         anything else
  both-error       R and Rust both fail     (R-only-error / Rust-only-error are listed separately)
"""
import csv, json, math, os, statistics, subprocess, sys, tempfile
from collections import defaultdict

ROOT = sys.argv[1]
BIN = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] else os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../target/release/treewas")
TOL = 1e-9


def num(x):
    if isinstance(x, str):
        m = {"NA": math.nan, "NaN": math.nan, "nan": math.nan, "": math.nan, "Inf": math.inf, "-Inf": -math.inf}
        if x in m:
            return m[x]
    return float(x)


def close(a, b, tol=TOL):
    a, b = num(a), num(b)
    if math.isnan(a) and math.isnan(b):
        return True
    if math.isinf(a) or math.isinf(b):
        return a == b
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def aslist(x):
    return [] if x is None else (x if isinstance(x, list) else [x])


def run_rust(d, mode, case, nsubs=None, seed=1):
    out = os.path.join(d, f"rust_{mode}_s{seed}") + "/"
    cmd = [BIN, "run", "--snps", f"{d}/snps.tsv", "--phen", f"{d}/phen.tsv", "--tree", f"{d}/tree.nwk",
           "--out", out, "--seed", str(seed), "--write-null", "-q", "--mode", mode,
           "--test", ",".join(aslist(case["test"])), "--p-value", str(case["p_value"]),
           "--p-value-correct", case["p_value_correct"], "--p-value-by", case["p_value_by"]]
    if case["correct_prop"]:
        cmd.append("--correct-prop")
    if case.get("n_snps_sim") is not None:
        cmd += ["--n-snps-sim", str(int(case["n_snps_sim"]))]
    if case.get("phen_type"):
        cmd += ["--phen-type", case["phen_type"]]
    if nsubs is not None:
        nf = os.path.join(d, "nsubs.txt")
        open(nf, "w").write(" ".join(str(int(v)) for v in nsubs))
        cmd += ["--n-subs", nf]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return out, p


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare_r(d, mode, tag, case):
    """-> (class, details)"""
    r = json.load(open(f"{d}/r_{tag}.json"))
    # upstream R resolves polytomies randomly: replay the n.subs it drew
    nsubs = None
    if mode == "upstream-r" and not case.get("binary", True) and "error" not in r:
        nsubs = [int(x) for x in aslist(r["n_subs"])]
    out, p = run_rust(d, mode, case, nsubs)
    if "error" in r:
        return ("both-error" if p.returncode != 0 else "R-only-error"), r["error"].splitlines()[0]
    if p.returncode != 0:
        return "Rust-only-error", p.stderr.strip()[:200]
    s = json.load(open(out + "summary.json"))
    loci = read_tsv(out + "loci.tsv")
    nulls = read_tsv(out + "null_scores.tsv")
    rloci = aslist(r["loci"])
    hard, soft = [], []
    if [int(x) for x in aslist(r["n_subs"])] != [int(x) for x in s["data"]["n_subs"]["counts"]]:
        hard.append("n_subs")
    if int(r["n_sim"]) != s["data"]["n_loci_simulated"] or [l["locus"] for l in loci] != rloci:
        hard.append("loci/n_sim")
    for t, rt in r["tests"].items():
        st = s["tests"][t]
        if not close(rt["threshold"], st["threshold"]):
            hard.append(f"{t}:threshold")
        cd = [num(x) for x in aslist(rt["corr_dat"])]
        sd = [num(l[f"{t}.score"]) for l in loci]
        if len(cd) != len(sd) or any(not close(a, b) for a, b in zip(cd, sd)):
            hard.append(f"{t}:corr_dat")
        cs = [num(x) for x in aslist(rt["corr_sim"])]
        ss = [num(l[t]) for l in nulls]
        if len(cs) != len(ss) or any(not close(a, b) for a, b in zip(cs, ss)):
            hard.append(f"{t}:corr_sim")
        if sorted(aslist(rt["sig"])) != sorted(st.get("significant_loci", [])):
            hard.append(f"{t}:sig")
        pr = [num(x) for x in aslist(rt["p_vals"])]
        ps = [num(l[f"{t}.p_value"]) for l in loci]
        if any(not close(a, b) for a, b in zip(pr, ps)):
            soft.append(f"{t}:p")
    rc = sorted(x for x in aslist(r["combined"]) if x != "NA")
    if rc != sorted(s["combined_significant_loci"]):
        hard.append("combined")
    if hard:
        return "mismatch", ",".join(hard[:6])
    return ("p-ties", ",".join(soft)) if soft else ("identical", "")


def compare_native(d, case, mode="native", seed=1):
    """-> dict or None (`mode` with `seed` vs reference R run with seed 1)."""
    r = json.load(open(f"{d}/r_reference.json"))
    if "error" in r:
        return None
    out, p = run_rust(d, mode, case, seed=seed)
    if p.returncode != 0:
        return {"error": p.stderr.strip()[:200]}
    s = json.load(open(out + "summary.json"))
    res = {"same_sig": [], "ratio": []}
    for t, rt in r["tests"].items():
        st = s["tests"][t]
        res["same_sig"].append(sorted(aslist(rt["sig"])) == sorted(st.get("significant_loci", [])))
        a, b = num(rt["threshold"]), num(st["threshold"])
        if a > 0 and b > 0 and math.isfinite(a) and math.isfinite(b):
            res["ratio"].append(b / a)
    rc = sorted(x for x in aslist(r["combined"]) if x != "NA")
    res["same_combined"] = rc == sorted(s["combined_significant_loci"])
    return res


def main():
    cases = sorted(x for x in os.listdir(ROOT) if x.startswith("case"))
    table = defaultdict(lambda: defaultdict(int))
    detail = defaultdict(list)
    def new():
        return defaultdict(lambda: {"n": 0, "same_comb": 0, "sig_all": 0, "sig_n": 0, "sig_same": 0, "ratios": []})
    nat, base = new(), new()
    for c in cases:
        d = os.path.join(ROOT, c)
        case = json.load(open(f"{d}/case.json"))
        prof = case.get("profile", "?")
        for mode, tag in (("upstream-r", "upstream"), ("reference-r", "reference")):
            if not os.path.exists(f"{d}/r_{tag}.json"):
                continue
            cls, info = compare_r(d, mode, tag, case)
            table[(prof, mode)][cls] += 1
            table[("ALL", mode)][cls] += 1
            if cls in ("mismatch", "R-only-error", "Rust-only-error"):
                detail[mode].append(f"{c} [{prof}] {cls}: {info}")
        if os.path.exists(f"{d}/r_reference.json"):
            # native (seed 1) and, as the Monte-Carlo baseline, reference-r with another seed (2), vs reference R seed 1
            for store, mode, seed in ((nat, "native", 1), (base, "reference-r", 2)):
                res = compare_native(d, case, mode, seed)
                if res and "error" not in res:
                    for key in (prof, "ALL"):
                        a = store[key]
                        a["n"] += 1
                        a["same_comb"] += res["same_combined"]
                        a["sig_all"] += all(res["same_sig"])
                        a["sig_n"] += len(res["same_sig"])
                        a["sig_same"] += sum(res["same_sig"])
                        a["ratios"] += res["ratio"]
    classes = ["identical", "p-ties", "mismatch", "both-error", "R-only-error", "Rust-only-error"]
    print(f"\n{'profile':10} {'comparison':26}" + "".join(f"{k:>16}" for k in classes))
    for (prof, mode), row in sorted(table.items(), key=lambda kv: (kv[0][0] == "ALL", kv[0])):
        label = f"{mode} vs {'upstream' if mode == 'upstream-r' else 'reference'} R"
        print(f"{prof:10} {label:26}" + "".join(f"{row.get(k, 0):>16}" for k in classes))
    for title, store in (("native (seed 1) vs reference R (seed 1)", nat), ("BASELINE reference-r seed 2 vs reference R seed 1", base)):
        print(f"\n{title}")
        print(f"{'profile':10} {'cases':>6} {'all sig sets =':>15} {'per-test sig =':>15} {'combined =':>11} {'threshold ratio (min/median/max)':>36}")
        for prof, a in sorted(store.items(), key=lambda kv: (kv[0] == "ALL", kv[0])):
            r = a["ratios"]
            rr = f"{min(r):.2f} / {statistics.median(r):.2f} / {max(r):.2f}" if r else "-"
            print(f"{prof:10} {a['n']:>6} {a['sig_all']:>15} {a['sig_same']:>9}/{a['sig_n']:<5} {a['same_comb']:>11} {rr:>36}")
    for mode, lines in detail.items():
        print(f"\n--- {mode}: cases that are not identical / p-ties ({len(lines)}) ---")
        for l in lines[:60]:
            print("  " + l)


main()
