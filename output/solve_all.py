import math, numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

R = 150.0
RMAX = 147.0
NOTCH_ANGLE = {"Right": 0.0, "Top": 90.0, "Left": 180.0, "Bottom": 270.0}

def align(xy, notch):
    """Rotate clockwise so the notch ends up at 6 o'clock (Bottom = 270 deg)."""
    shift = math.radians((270.0 - NOTCH_ANGLE[notch]) % 360.0)   # CCW rotation amount
    c, s = math.cos(shift), math.sin(shift)
    return np.column_stack((xy[:, 0]*c - xy[:, 1]*s, xy[:, 0]*s + xy[:, 1]*c))

def ring_bucket(f):
    if f < 0.5: return "Inner"
    if f < 0.7: return "Mid"
    return "Outer"

def quad(x, y):
    if x >= 0: return "Q1" if y >= 0 else "Q4"
    return "Q2" if y >= 0 else "Q3"

def scratch_bucket(a):
    a %= 180.0
    if a < 22.5 or a >= 157.5: return "H"
    if a < 67.5: return "D1"
    if a < 112.5: return "V"
    return "D2"

def find_rings(xy, info):
    """Return list of (name, bucket, idx_array, extra) and the remaining mask."""
    r = np.hypot(xy[:, 0], xy[:, 1]); ang = np.degrees(np.arctan2(xy[:, 1], xy[:, 0])) % 360
    alive = np.ones(len(xy), bool); found = []
    grid = np.arange(0.20*R, 0.95*R + 1e-9, 0.25)
    banned = np.zeros(len(grid), bool)
    while True:
        counts = np.array([np.sum(alive & (np.abs(r - c) <= 5)) for c in grid])
        counts[banned] = -1
        k = int(np.argmax(counts))
        if counts[k] < 45: break
        r0 = grid[k]
        for _ in range(50):
            sel = alive & (np.abs(r - r0) <= 5)
            if not sel.any(): break
            n0 = r[sel].mean()
            if abs(n0 - r0) < 1e-9: break
            r0 = n0
        sel = alive & (np.abs(r - r0) <= 5)
        n = int(sel.sum())
        sig = float(np.std(r[sel])) if n else 99
        sectors = len(set((ang[sel] // 15).astype(int))) if n else 0
        f = r0 / R
        ok = n >= 45 and sig <= 3 and sectors >= 19 and 0.20 <= f <= 0.95
        info.append(("ring-cand", round(r0, 2), n, round(sig, 2), sectors, ok))
        if ok:
            if f < 0.80:
                found.append(("Ring", ring_bucket(f), np.where(sel)[0]))
            else:
                found.append(("EdgeRing", "", np.where(sel)[0]))
            alive &= ~sel
        else:
            banned |= np.abs(grid - grid[k]) <= 2.0
    return found, alive

def components(pts, thr=11.0):
    n = len(pts)
    if n == 0: return []
    pairs = cKDTree(pts).query_pairs(thr, output_type="ndarray")
    if len(pairs) == 0: return [[i] for i in range(n)]
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    k, lab = connected_components(g, directed=False)
    return [np.where(lab == i)[0] for i in range(k)]

def pca(p):
    c = p.mean(0); q = p - c
    w, v = np.linalg.eigh(np.cov(q.T)) if len(p) > 1 else (np.zeros(2), np.eye(2))
    order = np.argsort(w)[::-1]; w = w[order]; v = v[:, order]
    pr = q @ v
    length = pr[:, 0].max() - pr[:, 0].min(); width = pr[:, 1].max() - pr[:, 1].min()
    ang = math.degrees(math.atan2(v[1, 0], v[0, 0])) % 180.0
    sd_aspect = math.sqrt(w[0] / w[1]) if w[1] > 1e-12 else float("inf")
    return c, length, width, ang, sd_aspect

def detect(xy_in, info=None):
    """xy_in: Nx2 aligned coords. Returns list of (name, bucket)."""
    info = [] if info is None else info
    xy = np.asarray(xy_in, float)
    keep = np.hypot(xy[:, 0], xy[:, 1]) <= RMAX
    xy = xy[keep]
    patterns = []
    rings, alive = find_rings(xy, info)
    for name, b, idx in rings:
        patterns.append((name, b, len(idx)))
    # clusters and scratches share the same connectivity graph on remaining points
    rem = np.where(alive)[0]
    for comp in components(xy[rem]):
        idx = rem[comp]
        if len(idx) < 10: continue
        c, length, width, ang, sdasp = pca(xy[idx])
        ext_asp = length / width if width > 1e-9 else float("inf")
        info.append(("comp", len(idx), round(length, 1), round(width, 1), round(sdasp, 2), round(ext_asp, 2)))
        if len(idx) < 15: continue
        if sdasp <= 2.0:
            patterns.append(("Cluster", quad(c[0], c[1]), len(idx)))
        elif length >= 60 and width <= 4 and ext_asp >= 6:
            patterns.append(("Scratch", scratch_bucket(ang), len(idx)))
    return patterns


# ======================================================================
#  I/O helpers and milestones
# ======================================================================
import os, sys, json, csv, re, glob
from collections import defaultdict
from scipy.stats import fisher_exact

NATURAL_SORT_WAFER_IDS = False   # M2 supportingWafers: False = plain sorted() (A_W1;A_W10;A_W2), True = A_W1;A_W2;A_W10
LOT_SCOPE = 0.60

def nat(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]

def load_wafer(path):
    d = json.load(open(path))
    xy = np.array([[p["x"], p["y"]] for p in d["defectList"]], float).reshape(-1, 2)
    return d["metadata"], xy

def wafer_patterns(path):
    """Align (notch -> 6 o'clock) + detect.  Returns metadata and list of (name, bucket, n_defects)."""
    meta, xy = load_wafer(path)
    xy = align(xy, meta["notchPosition"]) if len(xy) else xy
    return meta, detect(xy) if len(xy) else []

def write_csv(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(header); w.writerows(rows)

CODE = {"Ring": "R", "EdgeRing": "ER", "Cluster": "C", "Scratch": "S"}

# ---------------- Milestone 1 ----------------
def m1_rows(wid, pats):
    if not pats:
        return [[wid, "", "Random", ""]]
    pats = sorted(pats, key=lambda p: (p[0], p[1]))
    cnt = defaultdict(int); rows = []
    for name, bucket, _ in pats:
        cnt[name] += 1
        rows.append([wid, f"{wid}-{CODE[name]}{cnt[name]}", name, bucket])
    return rows

def run_m1(root):
    all_rows = []
    files = sorted(glob.glob(os.path.join(root, "M1", "*.json")), key=nat)
    for i, f in enumerate(files, 1):
        meta, pats = wafer_patterns(f)
        rows = m1_rows(meta["waferID"], pats)
        write_csv(os.path.join(root, "M1", "output", f"TestCase_1_{i}.csv"),
                  ["waferID", "patternID", "patternName", "bucket"], rows)
        all_rows += rows
    return all_rows

# ---------------- Milestone 2 ----------------
def analyse_lot(paths):
    """Returns dict label -> {'wafers': set, 'intensity': int}, list of wafer ids, meta list."""
    labels = defaultdict(lambda: {"wafers": set(), "intensity": 0}); wafers = []; metas = []
    for p in paths:
        meta, pats = wafer_patterns(p)
        wid = meta["waferID"]; wafers.append(wid); metas.append(meta)
        for name, bucket, n in pats:
            labels[(name, bucket)]["wafers"].add(wid)
            labels[(name, bucket)]["intensity"] += n
    return labels, wafers, metas

def is_lot_scope(support, total):
    return support * 5 >= LOT_SCOPE * 5 * total - 1e-9 and support / total >= LOT_SCOPE - 1e-12

def run_m2(root):
    for d in sorted(glob.glob(os.path.join(root, "M2", "T*")), key=nat):
        if not os.path.isdir(d): continue
        k = int(re.sub(r"\D", "", os.path.basename(d)))
        paths = sorted(glob.glob(os.path.join(d, "*.json")), key=nat)
        labels, wafers, metas = analyse_lot(paths)
        lot = metas[0]["lotID"]; total = len(wafers); rows = []
        for (name, bucket) in sorted(labels):
            ws = sorted(labels[(name, bucket)]["wafers"], key=(nat if NATURAL_SORT_WAFER_IDS else None))
            rec = is_lot_scope(len(ws), total)
            rows.append([lot, name, bucket, "Lot" if rec else "Wafer", len(ws), total, "Yes" if rec else "No", ";".join(ws)])
        if not rows:
            rows = [[lot, "", "", "", 0, total, "No", ""]]
        write_csv(os.path.join(root, "M2", "output", f"TestCase_2_{k}.csv"),
                  ["lotID", "patternName", "bucket", "scope", "waferSupport", "totalWafers", "isRecurring", "supportingWafers"], rows)

# ---------------- Milestone 3 ----------------
def trend(series):
    tol = 0.10 * (sum(series) / len(series))
    inc = dec = False
    for a, b in zip(series, series[1:]):
        if b - a > tol: inc = True
        elif a - b > tol: dec = True
    if inc and dec: return "Fluctuating"
    if inc: return "Increasing"
    if dec: return "Decreasing"
    return "Stable"

def run_m3(root):
    for d in sorted(glob.glob(os.path.join(root, "M3", "T*")), key=nat):
        if not os.path.isdir(d): continue
        k = int(re.sub(r"\D", "", os.path.basename(d)))
        by = defaultdict(lambda: defaultdict(list)); seq = {}
        for p in sorted(glob.glob(os.path.join(d, "*.json")), key=nat):
            meta, _ = load_wafer(p)
            by[meta["processID"]][meta["lotID"]].append(p)
            seq[(meta["processID"], meta["lotID"])] = meta.get("lotSequence", meta.get("processSequence"))
        rows = []
        for proc in sorted(by):
            lots = sorted(by[proc], key=lambda l: seq[(proc, l)])
            info = {}
            for l in lots:
                labels, wafers, _ = analyse_lot(by[proc][l]); info[l] = (labels, len(wafers))
            seen = sorted({lab for l in lots for lab in info[l][0]})
            if not seen:
                rows.append([proc, "", "", "NotAcrossProcess", 0, len(lots), "", "N/A"]); continue
            for lab in seen:
                sup = [l for l in lots if lab in info[l][0] and is_lot_scope(len(info[l][0][lab]["wafers"]), info[l][1])]
                series = [info[l][0][lab]["intensity"] if lab in info[l][0] else 0 for l in lots]
                proc_scope = len(sup) / len(lots) >= LOT_SCOPE - 1e-12
                rows.append([proc, lab[0], lab[1], "Process" if proc_scope else "NotAcrossProcess",
                             len(sup), len(lots), ";".join(sup), trend(series) if proc_scope else "N/A"])
        write_csv(os.path.join(root, "M3", "output", f"TestCase_3_{k}.csv"),
                  ["processID", "patternName", "bucket", "processScope", "lotSupport", "totalLots", "supportingLots", "lotTrend"], rows)

# ---------------- Milestone 4 ----------------
def bh(pvals):
    m = len(pvals); order = sorted(range(m), key=lambda i: pvals[i]); adj = [0.0] * m; prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]; prev = min(prev, pvals[i] * m / rank); adj[i] = prev
    return adj

def bron_kerbosch(P, R_, X, adj, out):
    if not P and not X:
        out.append(sorted(R_)); return
    pivot = max(P | X, key=lambda u: len(adj[u] & P))
    for v in list(P - adj[pivot]):
        bron_kerbosch(P & adj[v], R_ | {v}, X & adj[v], adj, out)
        P = P - {v}; X = X | {v}

def run_m4(root, m1_rows_all):
    extra = list(csv.DictReader(open(os.path.join(root, "M4", "m4_extra_wafers.csv"))))
    rows = [dict(waferID=r[0], patternName=r[2], bucket=r[3]) for r in m1_rows_all] + extra
    wafers = defaultdict(set)
    for r in rows:
        wafers[r["waferID"]]                      # wafer counts toward N even if only Random
        if r["patternName"] != "Random":
            wafers[r["waferID"]].add((r["patternName"], r["bucket"]))
    N = len(wafers)
    labs = sorted({l for s in wafers.values() for l in s})
    nA = {l: sum(l in s for s in wafers.values()) for l in labs}
    cand = []
    for i, a in enumerate(labs):
        for b in labs[i + 1:]:
            obs = sum(a in s and b in s for s in wafers.values())
            if obs >= 1:                      # candidate pairs = labels that actually co-occur on >=1 wafer
                cand.append((a, b, obs))
    pv = []
    for a, b, obs in cand:
        table = [[obs, nA[a] - obs], [nA[b] - obs, N - nA[a] - nA[b] + obs]]
        pv.append(fisher_exact(table, alternative="greater")[1])
    q = bh(pv)
    edges = []
    for (a, b, obs), qq in zip(cand, q):
        lift = obs / (nA[a] * nA[b] / N)
        if obs >= 5 and lift >= 1.5 and qq <= 0.05:
            edges.append((a, b))
    edges.sort()
    out = os.path.join(root, "M4", "output")
    write_csv(os.path.join(out, "TestCase_4_1.csv"), ["patternA", "patternA_Bucket", "patternB", "patternB_Bucket"],
              [[a[0], a[1], b[0], b[1]] for a, b in edges])
    adj = defaultdict(set)
    for a, b in edges: adj[a].add(b); adj[b].add(a)
    cl = []; bron_kerbosch(set(adj), set(), set(), adj, cl)
    cl = sorted([c for c in cl if len(c) >= 3])
    crow = [[f"C{i}", j, n, b] for i, c in enumerate(cl, 1) for j, (n, b) in enumerate(c, 1)]
    write_csv(os.path.join(out, "TestCase_4_2.csv"), ["cliqueID", "memberOrder", "patternName", "bucket"], crow)
    return N, edges, cl

if __name__ == "__main__":
    root = sys.argv[1] if len(sys.argv) > 1 else "."
    m1 = run_m1(root); run_m2(root); run_m3(root)
    N, edges, cl = run_m4(root, m1)
    print(f"done. M4: N={N} wafers, {len(edges)} edges, {len(cl)} cliques")
