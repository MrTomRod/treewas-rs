# usage: gen_data.py <dir with edges.tsv,tips.txt> <n> <L> <seed> <binary|continuous> <na_rate> <n_assoc>
# Writes snps.tsv.gz (individuals in rows, 0/1/NA), phen.tsv, truth.txt (associated loci) into <dir>.
import sys, gzip, numpy as np
d, n, L, seed, ptype, na_rate, n_assoc = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], float(sys.argv[6]), int(sys.argv[7])
import os; EFF = tuple(float(x) for x in os.environ.get("EFFECT", "1.0,2.0").split(","))
rng = np.random.default_rng(seed)
E = np.loadtxt(f"{d}/edges.tsv", skiprows=1)
par, chi, ln = E[:, 0].astype(int), E[:, 1].astype(int), E[:, 2]
tips = [l.strip() for l in open(f"{d}/tips.txt")]
assert len(tips) == n
ne = len(par)
# cladewise edge order => tip leaves appear in DFS order; give each tip a DFS rank, each edge a contiguous [s,e) range
rank = {}; cnt = 0
for p, c in zip(par, chi):
    if c <= n: rank[c] = cnt; cnt += 1
lo = {}; hi = {}
for c in range(1, n + 1): lo[c] = rank[c]; hi[c] = rank[c] + 1
for p, c in zip(par[::-1], chi[::-1]):          # children before parents when walking cladewise order backwards
    lo[p] = min(lo.get(p, 10**9), lo[c]); hi[p] = max(hi.get(p, -1), hi[c])
S = np.array([lo[c] for c in chi]); T = np.array([hi[c] for c in chi])
order = np.empty(n, int)                         # DFS rank -> tip number (1-based)
for c, r in rank.items(): order[r] = c
# phenotype: Brownian motion along the tree
val = {int(par[0]): 0.0}
for p, c, l in zip(par, chi, ln): val[c] = val[p] + rng.normal(0, np.sqrt(l))
bm = np.array([val[c] for c in order])           # by DFS rank
bm = (bm - bm.mean()) / bm.std()
def draw(m):
    """m loci with homoplasy: 1 + Geometric events, placed on branches proportional to length; root state Bernoulli(.2)"""
    k = rng.geometric(0.6, m)                    # events per locus: P(1)=.6, P(2)=.24, ...
    loc = np.repeat(np.arange(m), k)
    e = rng.choice(ne, loc.size, p=ln / ln.sum())
    D = np.zeros((n + 1, m), np.uint8)
    np.add.at(D, (S[e], loc), 1); np.add.at(D, (T[e], loc), 1)   # parity only
    X = np.cumsum(D[:n], axis=0, dtype=np.uint8) & 1
    X ^= (rng.random(m) < 0.2).astype(np.uint8)[None, :]
    return X
minmac = max(2, int(np.ceil(0.01 * n)))
G = np.empty((n, L), np.uint8); filled = 0
CH = max(1000, min(20000, 40_000_000 // n))
while filled < L:
    X = draw(min(L - filled, CH) * 2)
    s = X.sum(0, dtype=np.int64); mac = np.minimum(s, n - s)
    X = X[:, mac >= minmac][:, : L - filled]     # drop monomorphic/rare loci (MAC < 1%, min 2)
    G[:, filled: filled + X.shape[1]] = X; filled += X.shape[1]
perm = rng.permutation(L); G = G[:, perm]
# phenotype and associated loci
if ptype == "binary":
    ph = (bm > np.quantile(bm, 0.6)).astype(np.uint8)
    pos = np.sort(rng.choice(L, n_assoc, replace=False))
    for j, p in enumerate(pos):
        flip = rng.random(n) < (0.03 if j % 2 == 0 else 0.08)    # 3 % / 8 % of tips discordant
        x = ph ^ flip.astype(np.uint8)
        if rng.random() < 0.5: x ^= 1
        G[:, p] = x
    phs = [str(int(v)) for v in ph]
else:
    # a few common loci (MAF 15-50 %) drive the phenotype on top of the BM trait
    s = G.sum(0, dtype=np.int64); maf = np.minimum(s, n - s) / n
    cand = np.where(maf >= 0.15)[0]
    pos = np.sort(rng.choice(cand, n_assoc, replace=False))
    effect = rng.choice([-1, 1], n_assoc) * rng.uniform(EFF[0], EFF[1], n_assoc)
    y = bm * 0.7 + rng.normal(0, 0.7, n) + (G[:, pos] * effect).sum(1)
    phs = [f"{v:.5f}" for v in y]
phs_by_tip = {int(order[r]): phs[r] for r in range(n)}     # phs is by DFS rank
# row order = DFS rank order? use a shuffled order to avoid giving tools a pre-sorted matrix
ro = rng.permutation(n)
Gf = G
NA = rng.random((n, L)) < na_rate if na_rate > 0 else None
names = [f"L{i+1:07d}" for i in range(L)]
open(f"{d}/truth.txt", "w").write("\n".join(names[p] for p in pos) + "\n")
with open(f"{d}/phen.tsv", "w") as f:
    f.write("id\tphen\n")
    for r in ro: f.write(f"{tips[order[r]-1]}\t{phs[r]}\n")
tab = np.frombuffer(b"\t", np.uint8)
with gzip.open(f"{d}/snps.tsv.gz", "wb", compresslevel=3) as f:
    f.write(("id\t" + "\t".join(names) + "\n").encode())
    for r in ro:
        row = Gf[r]
        if NA is None:
            buf = np.empty(2 * L, np.uint8); buf[0::2] = row + 48; buf[1::2] = 9; buf[-1] = 10
            f.write(("%s\t" % tips[order[r]-1]).encode() + buf.tobytes())
        else:
            vals = np.where(NA[r], 0, row + 48 + 0).astype(np.uint8)
            line = "\t".join(np.where(NA[r], "NA", np.where(row == 1, "1", "0")))
            f.write((tips[order[r]-1] + "\t" + line + "\n").encode())
print("done", n, L, "assoc", [names[p] for p in pos][:10])
