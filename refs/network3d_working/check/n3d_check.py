# A check of scripts/rule_in_network3d.jl written apart from it: the same definitions, other code.
#   python3 -I n3d_check.py counts <network.dat> <out.json>
#   python3 -I n3d_check.py oxygen <network.dat> <default|measured> <h_um> <out.json> <case> [<case> ...]
#        case: open | <w|f>:<abstract|width>:<TF length>:<both|alone>
# The network is read with its own parser; the vessels left without blood are found by solving a
# resistor network with random conductances and random pressures at the boundary nodes (the Julia
# script uses the blocks of the graph); the oxygen field by a vectorised red-black solver.
import sys, math, json, os, time
from collections import defaultdict
import numpy as np

UM = 1e-6

def floats(line):
    out = []
    for t in line.replace(",", " ").split():
        try:
            out.append(float(t))
        except ValueError:
            if out:
                break
    return out

def read_network(path):
    lines = open(path, "rb").read().decode("latin-1").replace("\r", "").split("\n")
    box = floats(lines[1].replace("\xef\xbb\xbf", ""))[:3]
    i = next(k for k, l in enumerate(lines) if "total number of segments" in l.lower())
    nseg = int(floats(lines[i])[0])
    segs = []
    for row in lines[i + 2:i + 2 + nseg]:
        t = row.split()
        segs.append((int(t[1]), int(t[2]), int(t[3]), float(t[4]), float(t[5])))      # type, from, to, diameter, flow
    j = next(k for k in range(i + 2 + nseg, len(lines)) if "number of nodes" in lines[k].lower())
    nnod = int(floats(lines[j])[0])
    nodes = {}
    for row in lines[j + 2:j + 2 + nnod]:
        t = row.split()
        nodes[int(t[0])] = (float(t[1]) * UM, float(t[2]) * UM, float(t[3]) * UM)
    b = next(k for k in range(j + 2 + nnod, len(lines)) if "number of boundary" in lines[k].lower())
    nb = int(floats(lines[b])[0])
    bnodes = [int(lines[b + 2 + m].split()[0]) for m in range(nb)]
    return [v * UM for v in box], segs, nodes, bnodes

def flow_factor(netfile):
    f = os.path.join(os.path.dirname(os.path.abspath(netfile)), "SoluteParams.dat")
    if not os.path.isfile(f):
        return None
    for l in open(f, "rb").read().decode("latin-1").split("\n"):
        if "factor to vary flows" in l.lower():
            return float(l.split()[0])
    return None

class Net:
    def __init__(self, path):
        self.box, self.segs, self.nodes, self.bnodes = read_network(path)
        self.factor = flow_factor(path)
        segs, nodes = self.segs, self.nodes
        self.ns = len(segs)
        self.SL = [math.dist(nodes[s[1]], nodes[s[2]]) for s in segs]
        self.SD = [s[3] * UM for s in segs]
        self.SQ = [s[4] for s in segs]
        self.SG = [32 * (abs(s[4]) * 1e-12 / 60) / (math.pi * (s[3] * UM) ** 3) for s in segs]
        inc = defaultdict(list)
        for k, s in enumerate(segs):
            inc[s[1]].append(k); inc[s[2]].append(k)
        bset = set(self.bnodes)
        isend = {n: (n in bset) or len(inc[n]) != 2 for n in nodes}
        self.deg = {n: len(inc[n]) for n in nodes}
        vessel_of = [-1] * self.ns
        self.vessels = []
        for s0 in range(self.ns):
            if vessel_of[s0] >= 0:
                continue
            v = len(self.vessels); vessel_of[s0] = v; chain = [s0]; ends = []
            for start in (segs[s0][1], segs[s0][2]):
                n, cur = start, s0
                while not isend[n]:
                    nxt = inc[n][0] if inc[n][1] == cur else inc[n][1]
                    if vessel_of[nxt] >= 0:
                        break
                    vessel_of[nxt] = v; chain.append(nxt)
                    n = segs[nxt][2] if segs[nxt][1] == n else segs[nxt][1]; cur = nxt
                ends.append(n)
            self.vessels.append((chain, ends[0], ends[1]))
        self.vessel_of = vessel_of
        self.nv = len(self.vessels)
        L, G, D = self.SL, self.SG, self.SD
        self.VLEN = np.array([sum(L[s] for s in c) for c, _, _ in self.vessels])
        self.VDIAM = np.array([sum(L[s] * D[s] for s in c) for c, _, _ in self.vessels]) / self.VLEN
        self.VSHEAR = np.array([sum(L[s] * G[s] for s in c) for c, _, _ in self.vessels]) / self.VLEN
        self.VLOW = np.array([min(G[s] for s in c) for c, _, _ in self.vessels])
        self.totlen = sum(L)
        self.inflow = sum(abs(s[4]) for s in segs if (s[1] in bset and s[4] > 0) or (s[2] in bset and s[4] < 0))

    def levels(self):
        out = [("w", 1.0)]
        if self.factor is not None and self.factor != 1.0:
            out.append(("f", self.factor))
        return out

    # the rule
    @staticmethod
    def thr20(L):                      # L in um; straight lines, the first and the last continued
        xs, ys = (100.0, 200.0, 400.0, 800.0), (19.4, 37.0, 71.7, 140.1)
        k = 0 if L <= xs[1] else (1 if L <= xs[2] else 2)
        return ys[k] + (ys[k + 1] - ys[k]) * (L - xs[k]) / (xs[k + 1] - xs[k])

    @staticmethod
    def wfac(d):                       # d in um; straight lines, the end values kept beyond
        xs, ys = (8.0, 10.0, 14.0, 20.0, 28.0, 40.0), (2.4, 1.804, 1.258, 1.0, 0.905, 0.851)
        if d <= xs[0]: return ys[0]
        if d >= xs[-1]: return ys[-1]
        k = max(i for i in range(len(xs) - 1) if xs[i] <= d)
        return ys[k] + (ys[k + 1] - ys[k]) * (d - xs[k]) / (xs[k + 1] - xs[k])

    def clotted(self, fac, L, rule, capped=False, lowest=False):
        out = np.zeros(self.nv, bool); gaps = []
        for v in range(self.nv):
            Le = min(L, self.VLEN[v] / UM) if capped else L
            thr = self.thr20(Le) * (self.wfac(self.VDIAM[v] / UM) if rule == "width" else 1.0)
            g = fac * (self.VLOW[v] if lowest else self.VSHEAR[v])
            out[v] = g < thr; gaps.append(abs(g / thr - 1))
        return out, min(gaps)

    def carrying(self, isopen, seed):
        # flows in a resistor network: random conductance on every open vessel, random pressure at every boundary node.
        # Nodes that no open path joins to a boundary node are left out of the solve (their vessels carry nothing).
        rng = np.random.default_rng(seed)
        ids = sorted(self.nodes); pos = {n: k for k, n in enumerate(ids)}; N = len(ids)
        g = rng.uniform(0.5, 2.0, self.nv); pb = {n: rng.uniform(0.0, 1.0) for n in self.bnodes}
        adj = defaultdict(list)
        for v, (_, a, b) in enumerate(self.vessels):
            if isopen[v] and a != b:
                adj[a].append(b); adj[b].append(a)
        reached = set(self.bnodes); stack = list(self.bnodes)
        while stack:
            n = stack.pop()
            for m in adj[n]:
                if m not in reached:
                    reached.add(m); stack.append(m)
        A = np.zeros((N, N))
        for v, (_, a, b) in enumerate(self.vessels):
            if isopen[v] and a != b:
                i, j = pos[a], pos[b]
                A[i, i] += g[v]; A[j, j] += g[v]; A[i, j] -= g[v]; A[j, i] -= g[v]
        p = np.zeros(N); isb = np.zeros(N, bool)
        for n in self.bnodes:
            isb[pos[n]] = True; p[pos[n]] = pb[n]
        I = np.array([pos[n] for n in ids if n in reached and not isb[pos[n]] and adj[n]], dtype=int); B = np.where(isb)[0]
        if len(I):
            p[I] = np.linalg.solve(A[np.ix_(I, I)], -A[np.ix_(I, B)] @ p[B])
        q = np.array([g[v] * (p[pos[a]] - p[pos[b]]) if (isopen[v] and a != b and a in reached) else 0.0 for v, (_, a, b) in enumerate(self.vessels)])
        rel = np.abs(q)                                      # pressures lie in 0..1 and conductances in 0.5..2, so a flow that is there is far above rounding
        yes = rel > 1e-9
        self.gap = (float(rel[yes].min()) if yes.any() else None, float(rel[~yes & isopen].max()) if (~yes & isopen).any() else None)
        return yes

    def dry(self, clot):
        c1 = self.carrying(~clot, 1); g1 = self.gap; c2 = self.carrying(~clot, 2)
        if not (c1 == c2).all():
            print("   the two random networks disagree on", int((c1 != c2).sum()), "vessels; gaps", g1, self.gap)
        self.worst = (min(getattr(self, "worst", (1.0, 0.0))[0], g1[0] or 1.0, self.gap[0] or 1.0), max(getattr(self, "worst", (1.0, 0.0))[1], g1[1] or 0.0, self.gap[1] or 0.0))
        return ~clot & ~(c1 | c2)

def quantile(v, q):
    s = np.sort(np.asarray(v)); n = len(s)
    t = q * (n - 1); k = min(int(math.floor(t)), n - 2)
    return float(s[k] + (s[k + 1] - s[k]) * (t - k))

TF = (100, 200, 250, 300, 350, 400, 500, 600)

def counts(path, outfile):
    net = Net(path); box = net.box
    vol = box[0] * box[1] * box[2]
    res = {"box_um": [b / UM for b in box], "segments": net.ns, "nodes": len(net.nodes), "boundary": len(net.bnodes), "vessels": net.nv,
           "vessel_len_median_um": quantile(net.VLEN, 0.5) / UM, "vessel_len_min_um": float(net.VLEN.min() / UM), "vessel_len_max_um": float(net.VLEN.max() / UM),
           "pct_shorter_100": 100 * float((net.VLEN < 100 * UM).mean()), "pct_longer_350": 100 * float((net.VLEN > 350 * UM).mean()),
           "total_len_mm": net.totlen * 1e3, "density_mm_per_mm3": net.totlen / vol * 1e-6, "spacing_um": 1 / math.sqrt(math.sqrt(3) / 2 * net.totlen / vol) / UM,
           "blood_pct": 100 * sum(math.pi * d * d / 4 * l for d, l in zip(net.SD, net.SL)) / vol,
           "diam_median_um": quantile(net.SD, 0.5) / UM, "diam_min_um": min(net.SD) / UM, "diam_max_um": max(net.SD) / UM,
           "pct_len_thinner_8": 100 * sum(l for d, l in zip(net.SD, net.SL) if d < 8 * UM) / net.totlen,
           "pct_len_wider_40": 100 * sum(l for d, l in zip(net.SD, net.SL) if d > 40 * UM) / net.totlen,
           "inflow_as_written": net.inflow, "factor": net.factor, "degrees": {str(k): sum(1 for n in net.deg.values() if n == k) for k in sorted(set(net.deg.values()))},
           "all_carry_when_open": bool(net.carrying(np.ones(net.nv, bool), 1).all()), "levels": [], "rows": [], "other": []}
    for key, fac in net.levels():
        g = fac * net.VSHEAR
        res["levels"].append({"key": key, "fac": fac, "inflow_nl_min": fac * net.inflow, "perfusion_ml_ml_min": fac * net.inflow / (vol * 1e9) * 1e-3,
                              "shear_median": quantile(g, 0.5), "shear_p10": quantile(g, 0.1), "shear_p90": quantile(g, 0.9), "shear_min": float(g.min()), "shear_max": float(g.max())})
    mingap = 1.0
    for key, fac in net.levels():
        for rule in ("abstract", "width"):
            for L in TF:
                clot, gap = net.clotted(fac, L, rule); mingap = min(mingap, gap)
                dry = net.dry(clot); ns = clot | dry
                res["rows"].append({"level": key, "rule": rule, "L": L, "thr20": net.thr20(L), "clot": int(clot.sum()), "clot_pct": 100 * float(clot.mean()),
                                    "clot_len": 100 * float(net.VLEN[clot].sum() / net.totlen), "dry": int(dry.sum()), "dry_len": 100 * float(net.VLEN[dry].sum() / net.totlen),
                                    "nosupply_len": 100 * float(net.VLEN[ns].sum() / net.totlen), "nosupply": int(ns.sum())})
        for L in TF:
            row = {"level": key, "L": L}
            for name, kw in (("abstract", dict(rule="abstract")), ("width", dict(rule="width")), ("abstract_capped", dict(rule="abstract", capped=True)),
                             ("width_capped", dict(rule="width", capped=True)), ("abstract_lowest", dict(rule="abstract", lowest=True))):
                c, gap = net.clotted(fac, L, **kw); mingap = min(mingap, gap); row[name] = 100 * float(c.mean())
            res["other"].append(row)
    res["smallest_gap_to_a_threshold"] = mingap
    json.dump(res, open(outfile, "w"), indent=1)
    print("smallest flow of a vessel counted as carrying, and largest of one counted as not, (pressures 0 to 1, conductances 0.5 to 2):", net.worst)
    print("vessels", net.nv, "| smallest relative gap between a vessel's shear rate and a threshold:", f"{mingap:.2e}", "| every vessel carries flow when all are open:", res["all_carry_when_open"])

# ---------------------------------------------------------------------------------------------------- oxygen
def lumen(dims, h, a, b, r):
    nx, ny, nz = dims
    ux, uy, uz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
    L2 = ux * ux + uy * uy + uz * uz
    cl = lambda v, n: max(1, min(n, v))
    lo = lambda p, q: int(math.floor((min(p, q) - r) / h)) + 1
    hi = lambda p, q: int(math.ceil((max(p, q) + r) / h))
    I = np.arange(cl(lo(a[0], b[0]), nx), cl(hi(a[0], b[0]), nx) + 1)
    J = np.arange(cl(lo(a[1], b[1]), ny), cl(hi(a[1], b[1]), ny) + 1)
    K = np.arange(cl(lo(a[2], b[2]), nz), cl(hi(a[2], b[2]), nz) + 1)
    x = ((I - 0.5) * h - a[0])[:, None, None]; y = ((J - 0.5) * h - a[1])[None, :, None]; z = ((K - 0.5) * h - a[2])[None, None, :]
    t = np.clip((x * ux + y * uy + z * uz) / L2, 0.0, 1.0) if L2 > 0 else 0.0 * (x + y + z)
    inside = (x - t * ux) ** 2 + (y - t * uy) ** 2 + (z - t * uz) ** 2 <= r * r
    ii, jj, kk = np.nonzero(inside)
    cells = set(zip((I[ii] - 1).tolist(), (J[jj] - 1).tolist(), (K[kk] - 1).tolist()))
    steps = max(1, int(math.ceil(4 * math.sqrt(L2) / h)))
    for s in range(steps + 1):
        t = s / steps
        i = int(math.floor((a[0] + t * ux) / h)); j = int(math.floor((a[1] + t * uy) / h)); k = int(math.floor((a[2] + t * uz) / h))
        if 0 <= i < nx and 0 <= j < ny and 0 <= k < nz:
            cells.add((i, j, k))
    return cells

def solve(par, fixed, inert, h, w, tol, P0):
    K = par["D"] * par["alpha"]; c = par["M0"] / K * h * h; Pm = par["Pm"]; Pb = par["P_blood"]
    shape = fixed.shape; N = fixed.size
    source = (fixed & ~inert).ravel(); tissue = (~fixed & ~inert).ravel()
    idx = np.arange(N).reshape(shape)
    par_ = (np.indices(shape).sum(axis=0) + 3) & 1          # (i + j + k) of one-based indices, as in the Julia solver
    def neighbours():
        for ax in range(3):
            for step in (-1, 1):
                nb = np.full(shape, N, dtype=np.int64)        # N points at a spare cell that holds zero
                src = [slice(None)] * 3; dst = [slice(None)] * 3
                if step == -1: dst[ax] = slice(1, None); src[ax] = slice(None, -1)
                else: dst[ax] = slice(None, -1); src[ax] = slice(1, None)
                nb[tuple(dst)] = idx[tuple(src)]
                yield nb.ravel()
    n = np.zeros(N); srcterm = np.zeros(N); nbt = []
    srcx = np.append(source, False); tisx = np.append(tissue, False)
    for nb in neighbours():
        n += 2.0 * srcx[nb] + 1.0 * tisx[nb]
        srcterm += 2.0 * Pb * srcx[nb]
        nbt.append(np.where(tisx[nb], nb, N))                # only tissue neighbours are read from the field
    P = np.zeros(N + 1)
    if P0 is None:
        P[:N][tissue] = 0.5 * Pb
    else:
        P[:N] = np.maximum(0.0, np.nan_to_num(P0.ravel(), nan=0.0)); P[:N][~tissue] = 0.0
    cols = []
    for colour in (0, 1):
        ids = np.where(tissue & (par_.ravel() == colour))[0]
        cols.append((ids, [nb[ids] for nb in nbt], n[ids], srcterm[ids]))
    sweeps = 0
    while True:
        sweeps += 1; change = 0.0
        for ids, nbs, nn, st in cols:
            S = st.copy()
            for nb in nbs:
                S += P[nb]
            b = nn * Pm + c - S
            with np.errstate(divide="ignore", invalid="ignore"):
                target = np.where(nn > 0, (-b + np.sqrt(b * b + 4 * nn * S * Pm)) / (2 * nn), 0.0)
            old = P[ids]; new = np.maximum(0.0, old + w * (target - old))
            P[ids] = new
            if len(ids): change = max(change, float(np.abs(new - old).max()))
        if change <= tol or sweeps >= 100000:
            break
    out = P[:N].copy(); out[source] = Pb; out[inert.ravel()] = np.nan
    used = float((par["M0"] * out[tissue] / (out[tissue] + Pm)).sum()) * h ** 3
    given = 0.0
    for nb in neighbours():
        m = tissue & srcx[nb]
        given += float((Pb - out[m]).sum())
    return out.reshape(shape), sweeps, change <= tol, (2 * K * h * given / used if used > 0 else 1.0)

def oxygen(path, which, h_um, outfile, cases):
    net = Net(path); h = h_um * UM; box = net.box
    par = dict(D=1.75e-9, alpha=1.06e-3, Pm=2.5, P_blood=60.0, M0=7.4e-3) if which == "default" else dict(D=1.75e-9, alpha=1.06e-3, Pm=2.5, P_blood=26.0, M0=10.7 * 1.06e-3)
    dims = tuple(int(math.ceil(b / h - 1e-9)) for b in box)
    cells = [set() for _ in range(net.nv)]
    for s, sg in enumerate(net.segs):
        cells[net.vessel_of[s]] |= lumen(dims, h, net.nodes[sg[1]], net.nodes[sg[2]], net.SD[s] / 2)
    def mask(vs):
        m = np.zeros(dims, bool)
        for v in vs:
            if cells[v]:
                ii, jj, kk = zip(*cells[v]); m[ii, jj, kk] = True
        return m
    anylumen = mask(range(net.nv)); ntissue = int((~anylumen).sum())
    margin = 50 * UM
    ini = np.array([margin < (i + 0.5) * h < box[0] - margin for i in range(dims[0])]); inj = np.array([margin < (j + 0.5) * h < box[1] - margin for j in range(dims[1])])
    inner = ini[:, None, None] & inj[None, :, None] & ~anylumen; ninner = int(inner.sum())
    reach = 144.6e-6 if which == "default" else 87.9e-6      # the one-dimensional distance for a 20 um vessel (printed by the Julia script); only the speed depends on it
    w = 2 / (1 + math.sin(math.pi * h / (3 * reach)))
    cache = outfile + ".open.npy"
    res = json.load(open(outfile)) if os.path.isfile(outfile) else {"dims": dims, "lumen_pct": 100 * float(anylumen.mean()), "tissue_cells": ntissue, "cases": {}}
    def run(nosupply, P0):
        fixed = mask([v for v in range(net.nv) if not nosupply[v]]); inert = anylumen & ~fixed
        t0 = time.time(); P, sweeps, ok, bal = solve(par, fixed, inert, h, w, 1e-5, P0)
        T = P[~anylumen]; Ti = P[inner]
        return P, {"vessels": int(nosupply.sum()), "length_pct": 100 * float(net.VLEN[nosupply].sum() / net.totlen), "necrotic": 100 * float((T < 0.7).sum()) / ntissue,
                   "hypoxic": 100 * float(((T >= 0.7) & (T < 7.0)).sum()) / ntissue, "necrotic_inner": 100 * float((Ti < 0.7).sum()) / ninner,
                   "hypoxic_inner": 100 * float(((Ti >= 0.7) & (Ti < 7.0)).sum()) / ninner, "sweeps": sweeps, "converged": bool(ok), "balance": bal, "seconds": round(time.time() - t0, 1)}
    if os.path.isfile(cache):
        Popen = np.load(cache)
    else:
        Popen, r = run(np.zeros(net.nv, bool), None); np.save(cache, Popen); res["cases"]["open"] = r
        print("open", r)
    lev = dict(net.levels())
    for case in cases:
        if case == "open" or case in res["cases"]:
            continue
        key, rule, L, what = case.split(":")
        clot, _ = net.clotted(lev[key], int(L), rule)
        ns = clot | net.dry(clot) if what == "both" else clot
        _, r = run(ns, Popen); res["cases"][case] = r
        print(case, r)
        json.dump(res, open(outfile, "w"), indent=1)
    json.dump(res, open(outfile, "w"), indent=1)

if __name__ == "__main__":
    if sys.argv[1] == "counts":
        counts(sys.argv[2], sys.argv[3])
    else:
        oxygen(sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5], sys.argv[6:])
