#!/usr/bin/env python3
"""
Deterministic table constructor for the C_12a Beardwood-Halton-Hammersley (BHH)
planar Euclidean strip-TSP Markov decision process upper bound.

Outputs exact convex-order (Edmundson-Madansky) upper bounds on expected edge
lengths, zero-cycle side-strip double-edge costs, and linear-forest topology
transitions into a binary file consumed by c12a_strip_mdp_cpu, c12a_table_audit,
and verify_c12a.

Usage:
  python3 c12a_em_tables.py <out.bin> <w> <W> <gap_mode> <Ng> <y_mode> <Ny> <side_mode> <allow_spur>

Example (full-scale W=2.45, w=6, Ng=6, Ny=11 configuration):
  python3 c12a_em_tables.py t_w6_Ng6_Ny11_W245.bin 6 2.45 \
      custom:0,0.16,0.44,0.82,1.30,1.90 6 edge0.075 11 2way_sym 1
"""
import itertools
import math
import struct
import sys
import numpy as np


def build_topologies(w, allow_spur=True, allow_skip=True):
    init = (1,) + (0,) * (w - 1)
    seen = {init: 0}
    topos = [init]
    trans = []

    def shift_and_add(st):
        out = []
        for i in range(1, w):
            val = st[i]
            out.append(2 + (val - 2 - 1) if val >= 2 else val)
        out.append(0)
        t = tuple(out)
        if t not in seen:
            seen[t] = len(topos)
            topos.append(t)
        return seen[t]

    def apply_merge_one_edge(st_list, a, b):
        sa, sb = st_list[a], st_list[b]
        if sa == 1:
            if sb == 0:
                st_list[b] = 1
            else:
                q = sb - 2
                st_list[b] = -1
                st_list[q] = 1
        else:
            p = sa - 2
            if sb == 0:
                st_list[b] = 2 + p
                st_list[p] = 2 + b
            elif sb == 1:
                st_list[b] = -1
                st_list[p] = 1
            else:
                q = sb - 2
                st_list[b] = -1
                st_list[p] = 2 + q
                st_list[q] = 2 + p

    idx = 0
    while idx < len(topos):
        st = topos[idx]
        acts = []
        s0 = st[0]
        if s0 == -1:
            nt = shift_and_add(st)
            acts.append((0, 0, 0, nt))
        elif s0 == 0:
            nt_shift = shift_and_add(st)
            if allow_skip:
                acts.append((3, 0, 0, nt_shift))
            if allow_spur:
                for u in range(1, w):
                    acts.append((4, u, 1 if st[u] != 0 else 0, nt_shift))
            for u in range(1, w):
                if st[u] == -1:
                    continue
                for v in range(u + 1, w):
                    if st[v] == -1:
                        continue
                    if st[u] == 2 + v:
                        continue
                    nl = list(st)
                    su = nl[u]
                    if su == 0:
                        nl[0] = 2 + u
                        nl[u] = 2 + 0
                    elif su == 1:
                        nl[0] = 1
                        nl[u] = -1
                    else:
                        p = su - 2
                        nl[u] = -1
                        nl[0] = 2 + p
                        nl[p] = 2 + 0
                    apply_merge_one_edge(nl, 0, v)
                    nt = shift_and_add(nl)
                    acts.append((2, u, v, nt))
        else:
            for v in range(1, w):
                if st[v] == -1:
                    continue
                if s0 == 2 + v:
                    continue
                nl = list(st)
                apply_merge_one_edge(nl, 0, v)
                nt = shift_and_add(nl)
                acts.append((1, v, 0, nt))
        trans.append(acts)
        idx += 1
    return topos, trans


def build_em_tables(W, gap_cuts, y_cuts, M_sub=24, T_tail=20.0):
    Ng = len(gap_cuts)
    Ny = len(y_cuts) - 1
    p_g = np.zeros(Ng, dtype=np.float64)
    for j in range(Ng):
        a = gap_cuts[j]
        p_g[j] = (math.exp(-a) - math.exp(-gap_cuts[j + 1])) if (j + 1 < Ng) else math.exp(-a)
    p_y = np.diff(y_cuts).astype(np.float64)

    bin_atoms = []
    for j in range(Ng):
        a = gap_cuts[j]
        pb = p_g[j]
        pts_d = {}
        if j + 1 < Ng:
            b = gap_cuts[j + 1]
            edges = np.linspace(a, b, M_sub + 1)
            tp, tm = 0.0, 0.0
        else:
            edges = np.linspace(a, a + T_tail, M_sub * 4 + 1)
            tp = math.exp(-T_tail)
            tm = a + T_tail + 1.0
        for k in range(len(edges) - 1):
            L, R = float(edges[k]), float(edges[k + 1])
            d = R - L
            sub_p = (math.exp(-L) - math.exp(-R)) / pb
            mu = ((L + 1.0) * math.exp(-L) - (R + 1.0) * math.exp(-R)) / (math.exp(-L) - math.exp(-R))
            pts_d[L] = pts_d.get(L, 0.0) + sub_p * (R - mu) / d
            pts_d[R] = pts_d.get(R, 0.0) + sub_p * (mu - L) / d
        pts = np.array(sorted(pts_d.keys()), dtype=np.float64)
        wts = np.array([pts_d[x] for x in pts], dtype=np.float64)
        bin_atoms.append((pts, wts, tp, tm))

    M_y = 12
    y_atoms = []
    for ky in range(Ny):
        L0, R0 = float(y_cuts[ky]), float(y_cuts[ky + 1])
        edges = np.linspace(L0, R0, M_y + 1)
        pts_d = {}
        for k in range(M_y):
            pts_d[float(edges[k])] = pts_d.get(float(edges[k]), 0.0) + 0.5 / M_y
            pts_d[float(edges[k + 1])] = pts_d.get(float(edges[k + 1]), 0.0) + 0.5 / M_y
        pts = np.array(sorted(pts_d.keys()), dtype=np.float64)
        wts = np.array([pts_d[x] for x in pts], dtype=np.float64)
        y_atoms.append((pts, wts))

    du_atoms = {}
    for ya in range(Ny):
        for yb in range(ya, Ny):
            pa, wa = y_atoms[ya]
            pb, wb = y_atoms[yb]
            diff = np.round(np.abs((pa[:, None] - pb[None, :]).ravel()), 12)
            wt = (wa[:, None] * wb[None, :]).ravel()
            uniq, inv = np.unique(diff, return_inverse=True)
            uw = np.bincount(inv, weights=wt)
            du_atoms[(ya, yb)] = (uniq, uw)
            du_atoms[(yb, ya)] = (uniq, uw)

    return p_g, p_y, bin_atoms, du_atoms


def convolve_gap_bins(gap_tuple, bin_atoms, h_grid=0.02):
    pts, wts, tp, tm = bin_atoms[gap_tuple[0]]
    fin_p = float(wts.sum())
    fin_m = float((pts * wts).sum())
    tot_m = fin_m + tp * tm
    for j in gap_tuple[1:]:
        p2, w2, tp2, tm2 = bin_atoms[j]
        fin_p2 = float(w2.sum())
        fin_m2 = float((p2 * w2).sum())
        tot_m2 = fin_m2 + tp2 * tm2
        new_fin_p = fin_p * fin_p2
        new_tp = 1.0 - new_fin_p
        new_fin_m = fin_m * fin_p2 + fin_p * fin_m2
        new_tot_m = tot_m + tot_m2
        new_tail_EG = new_tot_m - new_fin_m
        Gsum = (pts[:, None] + p2[None, :]).ravel()
        Wprod = (wts[:, None] * w2[None, :]).ravel()
        idx = np.floor(Gsum / h_grid).astype(np.int64)
        frac = (Gsum - idx * h_grid) / h_grid
        max_i = int(idx.max()) + 2
        gw = np.zeros(max_i, dtype=np.float64)
        np.add.at(gw, idx, Wprod * (1.0 - frac))
        np.add.at(gw, idx + 1, Wprod * frac)
        nz = gw > 0
        pts = np.arange(max_i, dtype=np.float64)[nz] * h_grid
        wts = gw[nz]
        fin_p, fin_m, tp = new_fin_p, new_fin_m, new_tp
        tm = (new_tail_EG / new_tp) if new_tp > 0 else 0.0
        tot_m = new_tot_m
    return pts, wts, tp, tp * tm


def compute_dist_matrix(W, pts, wts, tp, tail_EG, du_atoms, Ny):
    M = np.zeros((Ny, Ny), dtype=np.float64)
    invW = 1.0 / W
    gW = pts * invW
    for ya in range(Ny):
        for yb in range(ya, Ny):
            du, dw = du_atoms[(ya, yb)]
            val = float(np.sum((wts[:, None] * dw[None, :]) * np.hypot(gW[:, None], W * du[None, :])))
            if tp > 0:
                edu = float(np.sum(du * dw))
                val += tail_EG * invW + tp * W * edu
            val += 1e-11
            M[ya, yb] = M[yb, ya] = val
    return M


def compute_zero_cycle_side_costs(W, y_cuts, mode="2way_sym"):
    """Compute cycle-free upper bounds on side-strip double-edge connection costs."""
    Ny = len(y_cuts) - 1

    def cap(r, d):
        out = np.zeros_like(r)
        m = r > d
        rm = r[m]
        out[m] = rm * rm * np.arccos(np.clip(d / rm, -1.0, 1.0)) - d * np.sqrt(np.maximum(0.0, rm * rm - d * d))
        return out

    def E_D_band_ub(delta, band_lo, band_hi, M_r=20000, R_max=14.0):
        d0 = delta + band_lo
        d1 = delta + band_hi
        ts = np.linspace(0.0, R_max, M_r + 1)
        rs = d0 + ts
        area = cap(rs, d0) - cap(rs, d1)
        surv = np.exp(-area)
        dt = R_max / M_r
        integral_ub = float(np.sum(surv[:-1]) * dt)
        tail_ub = float(surv[-1]) * 1.0
        return d0 + integral_ub + tail_ub

    def avg_ub(u_lo, u_hi, band_lo, band_hi, from_top=True, M_u=256):
        us = np.linspace(u_lo, u_hi, M_u + 1)
        tot = 0.0
        for k in range(M_u):
            d_max = W * (1.0 - us[k]) if from_top else W * us[k + 1]
            tot += 2.0 * E_D_band_ub(d_max, band_lo, band_hi)
        return tot / M_u + 1e-9

    costs = np.full(Ny, 1e9, dtype=np.float64)
    skip_mask = 0
    if mode == "none":
        pass
    elif mode == "top1":
        costs[Ny - 1] = avg_ub(y_cuts[Ny - 1], y_cuts[Ny], 0.0, W, from_top=True)
        skip_mask = (1 << (Ny - 1))
    elif mode == "top1_safebot1":
        costs[Ny - 1] = avg_ub(y_cuts[Ny - 1], y_cuts[Ny], 0.0, W, from_top=True)
        tau_top = (1.0 - y_cuts[Ny - 1]) * W
        costs[0] = avg_ub(y_cuts[0], y_cuts[1], tau_top, W, from_top=False)
        skip_mask = (1 << (Ny - 1)) | (1 << 0)
    elif mode == "2way_sym":
        # Symmetric two-way bipartite interface bound: per-point cost <= D_1(p) + D_safe(p).
        tau_bot = y_cuts[1] * W
        tau_top = (1.0 - y_cuts[Ny - 1]) * W
        c_top_D = avg_ub(y_cuts[Ny - 1], y_cuts[Ny], 0.0, W - tau_top, from_top=True)
        c_top_Dsafe = avg_ub(y_cuts[Ny - 1], y_cuts[Ny], tau_bot, W - tau_top, from_top=True)
        costs[Ny - 1] = 0.5 * (c_top_D + c_top_Dsafe) + 1e-9
        c_bot_D = avg_ub(y_cuts[0], y_cuts[1], 0.0, W - tau_bot, from_top=False)
        c_bot_Dsafe = avg_ub(y_cuts[0], y_cuts[1], tau_top, W - tau_bot, from_top=False)
        costs[0] = 0.5 * (c_bot_D + c_bot_Dsafe) + 1e-9
        skip_mask = (1 << (Ny - 1)) | (1 << 0)
    else:
        raise ValueError(f"Unsupported side_mode: {mode}")
    return costs, skip_mask


def main():
    if len(sys.argv) < 10:
        sys.stderr.write(
            "Usage: c12a_em_tables.py out.bin w W gap_mode Ng y_mode Ny side_mode allow_spur\n"
        )
        return 1

    out_path = sys.argv[1]
    w = int(sys.argv[2])
    W = float(sys.argv[3])
    gap_mode = sys.argv[4]
    Ng = int(sys.argv[5])
    y_mode = sys.argv[6]
    Ny = int(sys.argv[7])
    side_mode = sys.argv[8]
    allow_spur = int(sys.argv[9])

    if gap_mode.startswith("pow"):
        alpha = float(gap_mode[3:])
        max_cut = 2.60 if Ng == 6 else (2.85 if Ng == 7 else 2.40)
        gap_cuts = [0.0] + [max_cut * ((j / (Ng - 1)) ** alpha) for j in range(1, Ng)]
    elif gap_mode.startswith("custom:"):
        gap_cuts = [float(x) for x in gap_mode[7:].split(",")]
        if len(gap_cuts) != Ng:
            raise ValueError(f"Expected {Ng} gap_cuts, got {len(gap_cuts)}")
    else:
        raise ValueError(gap_mode)

    if y_mode == "unif":
        y_cuts = np.linspace(0.0, 1.0, Ny + 1)
    elif y_mode.startswith("edge"):
        tau = float(y_mode[4:])
        inner = np.linspace(tau, 1.0 - tau, Ny - 1)
        y_cuts = np.concatenate([[0.0], inner, [1.0]])
    elif y_mode.startswith("custom:"):
        y_cuts = np.array([float(x) for x in y_mode[7:].split(",")], dtype=np.float64)
        if len(y_cuts) != Ny + 1:
            raise ValueError(f"Expected {Ny + 1} y_cuts, got {len(y_cuts)}")
    else:
        raise ValueError(y_mode)

    print(f"Constructing C_12a tables: w={w} W={W:.6f} Ng={Ng} Ny={Ny} side={side_mode} spur={allow_spur}")
    print(f"  gap_cuts = {[round(x, 5) for x in gap_cuts]}")
    print(f"  y_cuts   = {[round(float(x), 5) for x in y_cuts]}")

    topos, trans = build_topologies(w, allow_spur=(allow_spur != 0), allow_skip=(side_mode != "none"))
    T = len(topos)
    p_g, p_y, bin_atoms, du_atoms = build_em_tables(W, gap_cuts, y_cuts)
    side_costs, skip_mask = compute_zero_cycle_side_costs(W, y_cuts, mode=side_mode)
    print(
        f"  T={T} topologies | skip_mask={bin(skip_mask)} | "
        f"side_costs={[round(float(x), 6) if x < 1e8 else 'INF' for x in side_costs]}"
    )

    dist_arrays = []
    for span in range(1, w):
        cache = {}
        arr = np.zeros((Ng ** span, Ny, Ny), dtype=np.float64)
        for flat_idx, tup in enumerate(itertools.product(range(Ng), repeat=span)):
            key = tuple(sorted(tup))
            if key not in cache:
                pts, wts, tp, tail_EG = convolve_gap_bins(key, bin_atoms)
                cache[key] = compute_dist_matrix(W, pts, wts, tp, tail_EG, du_atoms, Ny)
            arr[flat_idx] = cache[key]
        dist_arrays.append(arr)
        print(f"  span={span}: {Ng ** span} gap tuples ({len(cache)} unique multisets)")

    trans_off = [0]
    flat_acts = []
    for acts in trans:
        for a in acts:
            flat_acts.extend(a)
        trans_off.append(len(flat_acts) // 4)

    with open(out_path, "wb") as f:
        f.write(b"C12A")
        f.write(struct.pack("<iiiiiid", w, Ng, Ny, T, skip_mask, allow_spur, W))
        f.write(p_g.tobytes())
        f.write(p_y.tobytes())
        f.write(side_costs.tobytes())
        f.write(np.array(trans_off, dtype=np.int32).tobytes())
        f.write(struct.pack("<i", len(flat_acts) // 4))
        f.write(np.array(flat_acts, dtype=np.int32).tobytes())
        for arr in dist_arrays:
            f.write(arr.tobytes())
    print(f"Wrote {out_path} ({len(flat_acts) // 4} topology actions)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
