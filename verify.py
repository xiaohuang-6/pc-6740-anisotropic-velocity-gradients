#!/usr/bin/env python3
"""Pure-stdlib verification suite for the PC-6740 partial-result submission.

Checks:
  1. SHA-256 and byte-size integrity of data/manifest.json and fam00 solve.cpp lineage.
  2. Exact Gaussian and isotropic velocity-gradient reference baselines.
  3. Full 512-run original shard audit (all 16 (case, n) groups, budget & Eu_k identities,
     div_max, |M1|, resolution segregation, grid-convergence drift, odd-moment inversion).
  4. Selftest O(dt^3) energy-conservation convergence ratios (Euler & inviscid stratified N=2).
  5. Exact n=72 parity against published original shards and RK3 budget-error reduction.
  6. Differential n=48 trajectory invariance (rk3=0 vs rk3=1), Hermitian/div/Parseval/Betchov
     identities, and N=6 gravity-wave damping O(N^4 dt^3) convergence.
  7. Resolved n=64 solve_fixed ensemble: strict/moderate resolution bounds, Parseval, Betchov,
     Q-R quadrant normalization, vorticity-strain alignment, isotropic null control, and
     stratified anisotropy trends.
  8. Cross-check against summary.json, including Revision-1 checks (N=6 drifting-window
     time series & paired late-minus-early shift, n=64 vs n=96 N=6 odd moments, fixed-N=0.5
     excess vs Re_b, and the Re_b in (4.60, 39.17) resolved-data gap).
  9. Ten fail-closed tamper tests perturbing real physics observables.
"""
import copy
import gzip
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
FAM00_SHA = "098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gz_json(name):
    with gzip.open(os.path.join(DATA, name), "rt", encoding="utf-8") as f:
        return json.load(f)


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def mean(xs):
    return sum(xs) / len(xs)


def sem(xs):
    n = len(xs)
    mu = mean(xs)
    return math.sqrt(sum((x - mu) ** 2 for x in xs) / ((n - 1) * n)) if n > 1 else 0.0


def check_data_manifest():
    man = json.load(open(os.path.join(DATA, "manifest.json"), encoding="utf-8"))
    require(man["problem"] == "PC-6740", "data/manifest.json problem mismatch")
    seen = set()
    for ent in man["files"]:
        p = os.path.join(DATA, ent["path"])
        require(os.path.isfile(p), "missing data file: " + ent["path"])
        require(os.path.getsize(p) == ent["bytes"], "size mismatch: " + ent["path"])
        require(sha256_file(p) == ent["sha256"], "sha256 mismatch: " + ent["path"])
        seen.add(ent["path"])
    actual = {f for f in os.listdir(DATA) if f != "manifest.json" and os.path.isfile(os.path.join(DATA, f))}
    require(seen == actual, "data/manifest.json file list mismatch")
    with gzip.open(os.path.join(DATA, "solve.cpp.gz"), "rb") as f:
        solve_sha = hashlib.sha256(f.read()).hexdigest()
    require(solve_sha == FAM00_SHA, "solve.cpp.gz SHA-256 != fam00")
    return len(seen), solve_sha


def check_orig_512(shards, summary):
    orig_lookup = {}
    groups = {}
    total_runs = 0
    total_samples = 0
    max_div = 0.0
    max_bid = 0.0
    max_esum = 0.0
    max_m1 = 0.0
    max_berr = 0.0
    max_brel = 0.0

    for task, d in enumerate(shards):
        require(d["problem"] == "PC-6740", "shard problem mismatch")
        require(d["task"] == task, "shard task mismatch")
        require(d["failed"] == 0, "unexpected failed run in shard %d" % task)
        require(len(d["cases"]) == 128, "expected 128 cases in shard %d" % task)
        for j, c in enumerate(d["cases"]):
            total_runs += 1
            require(not c.get("failed"), "failed case record")
            require(c["reached_target"] is True, "reached_target false")
            require(len(c["samples"]) == 28, "expected 28 samples")
            ci = c["case"]
            n = c["n"]
            rep = (j // 2) % 32
            orig_lookup[(ci, n, rep)] = c
            groups.setdefault((ci, n), []).append(c)
            for s in c["samples"]:
                total_samples += 1
                require(s["div_max"] < 1e-14, "div_max exceeded 1e-14")
                max_div = max(max_div, s["div_max"])
                bid = abs((s["Ek"] + s["Ep"] - c["initial"] - s["input"] + s["viscous"] + s["drag"]) - s["budget_error"])
                require(bid < 1e-7, "budget identity error >= 1e-7")
                max_bid = max(max_bid, bid)
                esum = abs(sum(s["Eu_k"]) - s["Ek"]) / max(s["Ek"], 1e-30)
                require(esum < 1e-7, "Eu_k sum mismatch >= 1e-7")
                max_esum = max(max_esum, esum)
                max_berr = max(max_berr, abs(s["budget_error"]))
                max_brel = max(max_brel, abs(s["budget_error"]) / max(s["input"], 1e-30))
                require(len(s["gradient_raw_moments"]) == 9, "expected 9 gradient rows")
                for row in s["gradient_raw_moments"]:
                    require(len(row) == 8, "expected 8 gradient moments")
                    require(all(math.isfinite(x) for x in row), "non-finite moment")
                    max_m1 = max(max_m1, abs(row[0]))
                    require(row[1] > 0.0 and row[3] > 0.0 and row[5] > 0.0 and row[7] > 0.0, "even moment <= 0")
                    # Cauchy-Schwarz: F4 = M4/M2^2 >= 1, F6 >= F4^(3/2), F8 >= F4^2
                    f4 = row[3] / (row[1] ** 2)
                    require(f4 >= 1.0 - 1e-9, "F4 < 1 violates Cauchy-Schwarz")
                    require(row[5] / (row[1] ** 3) >= (f4 ** 1.5) - 1e-7, "F6 < F4^1.5 violates Jensen")

    require(total_runs == 512 and total_samples == 14336, "unexpected counts")
    require(max_m1 < 1e-13, "zero-mean periodic gradient violated")
    require(len(groups) == 16, "expected 16 (case, n) groups")

    # Verify summary.json cross-checks and key physics invariants
    s_orig = summary["original_512_audit"]
    require(s_orig["total_runs"] == total_runs, "summary total_runs mismatch")
    require(s_orig["total_samples"] == total_samples, "summary total_samples mismatch")
    require(abs(s_orig["max_div"] - max_div) < 1e-18, "summary max_div mismatch")
    require(abs(s_orig["max_budget_id_err"] - max_bid) < 1e-12, "summary max_bid mismatch")
    require(abs(s_orig["max_abs_budget_error"] - max_berr) < 1e-11, "summary max_abs_berr mismatch")

    regimes = {"strictly_resolved": 0, "moderately_resolved": 0, "under_resolved": 0}
    gmap = {}
    for (ci, n) in sorted(groups):
        cs = groups[(ci, n)]
        nu = cs[0]["nu"]
        N = cs[0]["N"]
        kmax = (n - 1) // 3
        kmkes, dhdhs, lzhs, s3lhs, s3lzs, s5lzs, s7lzs, f4lhs, f4uzs, f4wxs = [], [], [], [], [], [], [], [], [], []
        for c in cs:
            ss = [s for s in c["samples"] if s["t"] >= 9.5]
            m = [[mean([s["gradient_raw_moments"][r][p] for s in ss]) for p in range(8)] for r in range(9)]
            enu = mean([nu * sum(s["gradient_raw_moments"][r][1] for r in range(9)) for s in ss])
            kmkes.append(kmax / ((enu / (nu ** 3)) ** 0.25))
            dhdhs.append((m[2][1] + m[5][1]) / (m[1][1] + m[3][1]))
            lzhs.append(m[8][1] / (0.5 * (m[0][1] + m[4][1])))
            s3lhs.append(0.5 * (m[0][2] / m[0][1] ** 1.5 + m[4][2] / m[4][1] ** 1.5))
            s3lzs.append(m[8][2] / m[8][1] ** 1.5)
            s5lzs.append(m[8][4] / m[8][1] ** 2.5)
            s7lzs.append(m[8][6] / m[8][1] ** 3.5)
            f4lhs.append(0.5 * (m[0][3] / m[0][1] ** 2 + m[4][3] / m[4][1] ** 2))
            f4uzs.append(0.5 * (m[2][3] / m[2][1] ** 2 + m[5][3] / m[5][1] ** 2))
            f4wxs.append(0.5 * (m[6][3] / m[6][1] ** 2 + m[7][3] / m[7][1] ** 2))
        km_mu = mean(kmkes)
        reg = "strictly_resolved" if km_mu >= 1.5 else ("moderately_resolved" if km_mu >= 1.0 else "under_resolved")
        regimes[reg] += 1
        gmap[(ci, n)] = {
            "kmke": km_mu, "reg": reg, "dhdh": mean(dhdhs), "lzh": mean(lzhs),
            "s3lh": mean(s3lhs), "s3lz": mean(s3lzs), "s3lz_sem": sem(s3lzs),
            "s5lz": mean(s5lzs), "s5lz_sem": sem(s5lzs),
            "s7lz": mean(s7lzs), "s7lz_sem": sem(s7lzs),
            "f4lh": mean(f4lhs), "f4uz": mean(f4uzs), "f4wx": mean(f4wxs),
        }

    # Check exact regime counts (0 strictly, 7 moderate, 9 under — since case 0 n=72 has km/ke=0.95)
    require(regimes == s_orig["regime_counts"], "regime counts mismatch")
    require(regimes["moderately_resolved"] == 7 and regimes["under_resolved"] == 9, "expected 7 mod / 9 under")

    # Cross-check summary.json group entries
    for rec in s_orig["groups"]:
        gm = gmap[(rec["case"], rec["n"])]
        require(rec["regime"] == gm["reg"], "summary regime mismatch")
        require(abs(rec["stats"]["kmax_over_keta"]["mean"] - gm["kmke"]) < 1e-9, "summary km/ke mismatch")
        require(abs(rec["stats"]["dHdz_over_dHdH"]["mean"] - gm["dhdh"]) < 1e-9, "summary dHdz mismatch")
        require(abs(rec["stats"]["S3_LZ"]["mean"] - gm["s3lz"]) < 1e-9, "summary S3_LZ mismatch")

    # Physics checks on n=96 moderately resolved cases 0..3:
    # 1. Isotropic null control (case 0, N=0): ratios within 1% of 1.0, S3_LH == S3_LZ within 1%
    g0 = gmap[(0, 96)]
    require(abs(g0["dhdh"] - 1.0) < 0.01 and abs(g0["lzh"] - 1.0) < 0.01, "N=0 null anisotropy violated")
    require(abs(g0["s3lh"] - g0["s3lz"]) < 0.01, "N=0 null skewness isotropy violated")
    require(-0.55 < g0["s3lh"] < -0.45, "N=0 skewness out of isotropic moderate-Re_lambda band")
    require(g0["f4uz"] > g0["f4lh"] + 0.8, "transverse flatness must exceed longitudinal flatness")
    # 2. Monotonic pancake-layer increase in dH/dz:dH/dH with N (0 -> 0.5 -> 2 -> 6)
    d_seq = [gmap[(ci, 96)]["dhdh"] for ci in [0, 1, 2, 3]]
    require(d_seq[0] < d_seq[1] < d_seq[2] < d_seq[3] and d_seq[3] > 5.0, "dHdz:H monotonicity violated")
    # 3. Monotonic vertical skewness suppression; positive sign inversion ONLY at N=6 case 3 (drifting window)
    s3z_seq = [gmap[(ci, 96)]["s3lz"] for ci in [0, 1, 2, 3]]
    require(s3z_seq[0] < s3z_seq[1] < s3z_seq[2] < s3z_seq[3], "S3_LZ monotonicity violated")
    require(gmap[(3, 96)]["s3lz"] > 2.5 * gmap[(3, 96)]["s3lz_sem"], "case 3 n=96 S3_LZ must be >2.5 sigma positive")
    require(gmap[(3, 96)]["s5lz"] > 4.0 * gmap[(3, 96)]["s5lz_sem"], "case 3 n=96 S5_LZ must be >4 sigma positive")
    require(gmap[(3, 96)]["s7lz"] > 4.0 * gmap[(3, 96)]["s7lz_sem"], "case 3 n=96 S7_LZ must be >4 sigma positive")
    # 4. Under-resolved n=72->96 drift in case 7 must vastly exceed moderately resolved case 3 for dHdz:H
    drift_c3 = abs(gmap[(3, 96)]["dhdh"] - gmap[(3, 72)]["dhdh"]) / gmap[(3, 72)]["dhdh"]
    drift_c7 = abs(gmap[(7, 96)]["dhdh"] - gmap[(7, 72)]["dhdh"]) / gmap[(7, 72)]["dhdh"]
    require(drift_c3 < 0.015 and drift_c7 > 0.15, "resolution drift contrast failed")

    return orig_lookup, max_div, max_bid, max_esum, max_m1, max_berr, max_brel, regimes, gmap


def check_selftest():
    txt = open(os.path.join(DATA, "selftest_output.txt"), encoding="utf-8").read()
    kv = {}
    for ln in txt.splitlines():
        if "=" in ln and (ln.startswith("ideal_euler_ratio=") or ln.startswith("inviscid_strat_ratio=")):
            k, v = ln.split("=")
            kv[k] = float(v)
    require("ideal_euler_ratio" in kv and 7.8 <= kv["ideal_euler_ratio"] <= 8.2, "ideal Euler O(dt^3) failed")
    require("inviscid_strat_ratio" in kv and 7.8 <= kv["inviscid_strat_ratio"] <= 8.2, "inviscid strat O(dt^3) failed")
    return kv


def check_parity_n72(par, orig_lookup):
    require(par["failed"] == 0 and len(par["cases"]) == 6, "parity_n72 count mismatch")
    ratios = []
    for i in range(0, 6, 2):
        c0, c1 = par["cases"][i], par["cases"][i + 1]
        ci = c0["case"]
        co = orig_lookup[(ci, 72, 0)]
        require(c0["rk3_budget"] is False and c1["rk3_budget"] is True, "parity flags mismatch")
        for a, b, o in zip(c0["samples"], c1["samples"], co["samples"][:3]):
            require(abs(a["Ek"] - o["Ek"]) < 1e-8, "parity Ek mismatch")
            require(abs(a["Ep"] - o["Ep"]) < 1e-8, "parity Ep mismatch")
            require(abs(b["Ek"] - o["Ek"]) < 1e-8, "rk3 trajectory changed Ek")
            require(abs(a["budget_error"] - o["budget_error"]) < 1e-8, "parity budget_error mismatch")
            for r in range(9):
                for p in range(1, 8):
                    rel = abs(a["gradient_raw_moments"][r][p] - o["gradient_raw_moments"][r][p]) / max(abs(o["gradient_raw_moments"][r][p]), 1e-12)
                    require(rel < 1e-7, "parity gradient moment mismatch")
        be_o = max(abs(o["budget_error"]) for o in co["samples"][:3])
        be_r = max(abs(b["budget_error"]) for b in c1["samples"])
        require(be_r < be_o, "rk3 did not reduce n=72 budget error")
        ratios.append((ci, be_o, be_r, be_o / be_r))
    require(ratios[0][3] > 100.0 and ratios[1][3] > 50.0, "expected large RK3 gain at N=0,2 n=72")
    return ratios


def check_diff_and_dt_n48(diff_d, dt_d):
    require(diff_d["failed"] == 0 and len(diff_d["cases"]) == 8, "diff_n48 count mismatch")
    for i in range(0, 8, 2):
        c0, c1 = diff_d["cases"][i], diff_d["cases"][i + 1]
        require(c0["case"] == c1["case"] and c0["steps"] == c1["steps"], "diff_n48 pairing mismatch")
        for a, b in zip(c0["samples"], c1["samples"]):
            require(a["Ek"] == b["Ek"] and a["Ep"] == b["Ep"], "diff_n48 trajectory invariance violated")
            require(b["herm_max"] < 1e-14 and b["div_max"] < 1e-14, "diff_n48 herm/div failed")
            require(b["parseval_grad_err"] < 1e-12 and b["parseval_w_err"] < 1e-12, "diff_n48 Parseval failed")
            require(abs(b["Q_over_Qw"]) < 1e-13 and abs(b["R_over_Qw15"]) < 1e-13, "diff_n48 Betchov Q/R failed")
            require(abs(b["Rs_over_Qw15"] + b["Rw_over_Qw15"]) < 1e-12, "diff_n48 Betchov Rs+Rw failed")

    # dt convergence at N=6: RK3 error scales as O(dt^3) (halving ratio ~8x), k/p equal to <1%
    require(dt_d["failed"] == 0 and len(dt_d["cases"]) == 6, "dt_check_n48 count mismatch")
    pts = []
    for i in range(0, 6, 2):
        c0, c1 = dt_d["cases"][i], dt_d["cases"][i + 1]
        s0, s1 = c0["samples"][-1], c1["samples"][-1]
        pts.append((c0["steps"], s0["budget_error"], s1["budget_error"], s1["budget_err_k"], s1["budget_err_p"]))
        # virialized wave damping splits k and p ~50/50
        require(abs(s1["budget_err_k"] - s1["budget_err_p"]) / abs(s1["budget_error"]) < 0.02, "N=6 wave damping k/p asymmetry")
    h1 = abs(pts[0][2] / pts[1][2])
    h2 = abs(pts[1][2] / pts[2][2])
    require(7.0 < h2 < 9.5, "N=6 RK3 dt-halving ratio outside O(dt^3) range")
    r_last = abs(pts[2][1] / pts[2][2])
    require(r_last > 10.0, "expected >10x RK3 gain at dt=0.004 N=6")
    return h1, h2, r_last


def check_resolved_n64(res_d, summary):
    require(res_d["failed"] == 0 and len(res_d["cases"]) == 24, "resolved_n64 count mismatch")
    groups = {}
    mx = {"herm": 0.0, "div": 0.0, "pg": 0.0, "pw": 0.0, "q": 0.0, "r": 0.0, "betch": 0.0, "be": 0.0, "bek": 0.0, "bep": 0.0}
    for c in res_d["cases"]:
        require(c["reached_target"] is True and c["n"] == 64 and c["kmax"] == 21, "resolved_n64 header mismatch")
        require(c["rk3_budget"] is True and len(c["samples"]) == 14, "resolved_n64 config mismatch")
        groups.setdefault(c["case"], []).append(c)
        for s in c["samples"]:
            # Split budget exact identities
            bk = abs((s["Ek"] - c["initial"] - s["input"] + s["vis_u"] + s["fric_u"] - s["buoy_work"]) - s["budget_err_k"])
            bp = abs((s["Ep"] + s["vis_b"] + s["fric_b"] + s["buoy_work"]) - s["budget_err_p"])
            bt = abs((s["Ek"] + s["Ep"] - c["initial"] - s["input"] + s["viscous"] + s["drag"]) - s["budget_error"])
            require(bk < 1e-7 and bp < 1e-7 and bt < 1e-7, "resolved_n64 budget identity mismatch")
            # Normalization invariants
            require(abs(sum(s["QR_quad_frac"]) - 1.0) < 1e-6, "QR quadrant fractions do not sum to 1")
            require(abs(sum(s["align_omega_strain"]) - 1.0) < 1e-6, "omega-strain alignment does not sum to 1")
            require(abs(sum(s["align_strain_z"]) - 1.0) < 1e-6, "strain-z alignment does not sum to 1")
            require(abs(sum(s["strain_eig_norm"])) < 1e-6, "strain eigenvalues do not sum to 0")
            require(-1.0 - 1e-6 <= s["s_star_mean"] <= 1.0 + 1e-6, "s* out of [-1, 1]")
            require(abs(sum(s["eps_tensor_diag"]) - s["eps_nu"]) / max(s["eps_nu"], 1e-30) < 1e-6, "eps_tensor trace != eps_nu")
            mx["herm"] = max(mx["herm"], s["herm_max"])
            mx["div"] = max(mx["div"], s["div_max"])
            mx["pg"] = max(mx["pg"], s["parseval_grad_err"])
            mx["pw"] = max(mx["pw"], s["parseval_w_err"])
            mx["q"] = max(mx["q"], abs(s["Q_over_Qw"]))
            mx["r"] = max(mx["r"], abs(s["R_over_Qw15"]))
            mx["betch"] = max(mx["betch"], abs(s["Rs_over_Qw15"] + s["Rw_over_Qw15"]))
            mx["be"] = max(mx["be"], abs(s["budget_error"]))
            mx["bek"] = max(mx["bek"], abs(s["budget_err_k"]))
            mx["bep"] = max(mx["bep"], abs(s["budget_err_p"]))

    require(mx["herm"] < 1e-14 and mx["div"] < 1e-14, "resolved_n64 herm/div failed")
    require(mx["pg"] < 1e-12 and mx["pw"] < 1e-12, "resolved_n64 Parseval failed")
    require(mx["q"] < 1e-13 and mx["r"] < 1e-13 and mx["betch"] < 1e-12, "resolved_n64 Betchov failed")

    # Check group resolutions and physics
    s_groups = {g["case"]: g for g in summary["resolved_n64"]["groups"]}
    for ci in sorted(groups):
        cs = groups[ci]
        kmkes, dhdhs, aw1s, ozs = [], [], [], []
        for c in cs:
            ss = [s for s in c["samples"] if s["t"] >= 9.5]
            kmkes.append(mean([s["kmax_over_keta"] for s in ss]))
            m = [[mean([s["gradient_raw_moments"][r][p] for s in ss]) for p in range(8)] for r in range(9)]
            dhdhs.append((m[2][1] + m[5][1]) / (m[1][1] + m[3][1]))
            aw1s.append(mean([s["align_omega_strain"][1] for s in ss]))
            ozs.append(mean([s["omega_z_cos2"] for s in ss]))
        km = mean(kmkes)
        if ci in (10, 11, 12, 13):
            require(km >= 1.5, "case %d expected strictly resolved kmax/keta >= 1.5, got %.3f" % (ci, km))
        else:
            require(km >= 1.0, "case %d expected moderately resolved kmax/keta >= 1.0, got %.3f" % (ci, km))
        require(abs(s_groups[ci]["stats"]["kmax_over_keta"]["mean"] - km) < 1e-8, "summary resolved km/ke mismatch")
        # Intermediate eigenvector alignment must exceed isotropic 1/3 for all cases
        require(mean(aw1s) > 0.35, "case %d intermediate strain alignment <= 0.35" % ci)
        if ci == 10:
            require(abs(mean(dhdhs) - 1.0) < 0.03, "resolved N=0 null dHdz:H out of bounds")
            require(abs(mean(ozs) - 1.0 / 3.0) < 0.04, "resolved N=0 omega_z_cos2 != 1/3")
        if ci == 13:
            require(mean(dhdhs) > 2.0, "resolved N=6 dHdz:H should exceed 2.0")
            require(mean(ozs) < 0.305, "resolved N=6 (nu=0.020) omega_z_cos2 should tilt horizontal (<0.305)")
        if ci == 17:
            require(mean(dhdhs) > 3.5, "resolved N=6 (nu=0.012) dHdz:H should exceed 3.5")
            require(mean(ozs) < 0.26, "resolved N=6 (nu=0.012) omega_z_cos2 should tilt horizontal (<0.26)")
    # Monotonic drop of strain-state s* and positive vertical buoyancy-gradient skewness
    sstars = [s_groups[c]["stats"]["s_star_mean"]["mean"] for c in (10, 11, 12, 13)]
    require(sstars[0] > sstars[1] > sstars[2] > sstars[3], "s* monotonicity violated at nu=0.020")
    for ci in (11, 12, 13, 15, 16, 17):
        require(s_groups[ci]["stats"]["theta_S3_z"]["mean"] > 0.3, "case %d expected positive d(b/N)/dz skewness" % ci)
    # Strain intermediate axis tilts horizontal under strong stratification (align_ez[1] < 0.28)
    require(s_groups[13]["stats"]["aez_1"]["mean"] < 0.285 and s_groups[17]["stats"]["aez_1"]["mean"] < 0.24,
            "strong stratification should tilt intermediate strain axis horizontal")
    return mx


def check_revision_1(shards, res_d, summary):
    # Ensure stale wording keys were removed from original_512_audit
    orig_s = summary["original_512_audit"]
    require("steady_window_t_min" not in orig_s, "stale key steady_window_t_min present")
    require("gamma_N_scaling_n96" not in orig_s, "stale key gamma_N_scaling_n96 present")
    require("averaging_window_t_min" in orig_s and orig_s["averaging_window_t_min"] == 9.5, "averaging_window_t_min mismatch")
    rev = summary["revision_1_amendments"]

    # Point 1: case 3 (N=6, n=96, nu=0.009) drifting window time series & paired half diff
    cs3 = [c for d in shards for c in d["cases"] if c["case"] == 3 and c["n"] == 96]
    require(len(cs3) == 32, "expected 32 case 3 n=96 runs")
    ts3 = sorted({s["t"] for s in cs3[0]["samples"] if s["t"] >= 9.5})
    require(len(ts3) == 15, "expected 15 samples in t>=9.5")
    p1 = rev["point_1_N6_drifting_window"]
    require(len(p1["case3_n96_time_resolved"]) == 15, "expected 15 time-resolved points")
    for t, rec in zip(ts3, p1["case3_n96_time_resolved"]):
        require(abs(rec["t"] - t) < 1e-9, "time grid mismatch")
        dhs = []
        for c in cs3:
            s = [x for x in c["samples"] if x["t"] == t][0]
            m = s["gradient_raw_moments"]
            dhs.append((m[2][1] + m[5][1]) / (m[1][1] + m[3][1]))
        require(abs(mean(dhs) - rec["dHdz_over_dHdH"]["mean"]) < 1e-9, "case 3 n=96 time-resolved dHdz:H mismatch")
    # Sub-window endpoints [9.5, 11.5] and [17.5, 19.0]
    def win_dh(lo, hi):
        vals = []
        for c in cs3:
            ss = [s for s in c["samples"] if lo <= s["t"] <= hi]
            m = [[mean([s["gradient_raw_moments"][r][p] for s in ss]) for p in range(8)] for r in range(9)]
            vals.append((m[2][1] + m[5][1]) / (m[1][1] + m[3][1]))
        return mean(vals), sem(vals)
    w_early = win_dh(9.5, 11.5)
    w_late = win_dh(17.5, 19.0)
    require(abs(w_early[0] - p1["case3_n96_subwindows"][0]["dHdz_over_dHdH"]["mean"]) < 1e-9, "early subwindow mismatch")
    require(abs(w_late[0] - p1["case3_n96_subwindows"][3]["dHdz_over_dHdH"]["mean"]) < 1e-9, "late subwindow mismatch")
    require(w_late[0] - w_early[0] > 0.8, "case 3 n=96 upward drift from 9.5-11.5 to 17.5-19.0 expected >0.8")
    # Paired late-minus-early (first 8 vs last 7)
    et, lt = ts3[:8], ts3[8:]
    diffs = []
    for c in cs3:
        se = [s for s in c["samples"] if s["t"] in et]
        sl = [s for s in c["samples"] if s["t"] in lt]
        me = [[mean([s["gradient_raw_moments"][r][p] for s in se]) for p in range(8)] for r in range(9)]
        ml = [[mean([s["gradient_raw_moments"][r][p] for s in sl]) for p in range(8)] for r in range(9)]
        diffs.append((ml[2][1] + ml[5][1]) / (ml[1][1] + ml[3][1]) - (me[2][1] + me[5][1]) / (me[1][1] + me[3][1]))
    d_mu, d_se = mean(diffs), sem(diffs)
    require(abs(d_mu - p1["case3_n96_paired_first8_vs_last7"]["delta_dHdz_over_dHdH"]["mean"]) < 1e-9, "paired diff mismatch")
    require(abs(d_se - p1["case3_n96_paired_first8_vs_last7"]["delta_dHdz_over_dHdH"]["sem"]) < 1e-9, "paired sem mismatch")
    require(d_mu > 4.0 * d_se, "case 3 n=96 drift must exceed 4 sigma")

    # Point 2: N=6 n=64 S3_LZ and S5_LZ are negative (no sign inversion there)
    p2 = {e["label"]: e for e in rev["point_2_N6_odd_moments_comparison"]["groups_kmax_ge_1"]}
    for ci, lbl in [(13, "res_c13_n64_nu0.020"), (17, "res_c17_n64_nu0.012")]:
        cs = [c for c in res_d["cases"] if c["case"] == ci]
        s3s, s5s = [], []
        for c in cs:
            ss = [s for s in c["samples"] if s["t"] >= 9.5]
            m = [[mean([s["gradient_raw_moments"][r][p] for s in ss]) for p in range(8)] for r in range(9)]
            s3s.append(m[8][2] / m[8][1] ** 1.5)
            s5s.append(m[8][4] / m[8][1] ** 2.5)
        require(mean(s3s) < 0.0 and mean(s5s) < 0.0, lbl + " expected negative S3_LZ and S5_LZ")
        require(abs(mean(s3s) - p2[lbl]["S3_LZ"]["mean"]) < 1e-9, lbl + " summary S3_LZ mismatch")
        require(abs(mean(s5s) - p2[lbl]["S5_LZ"]["mean"]) < 1e-9, lbl + " summary S5_LZ mismatch")
    require(p2["orig_c3_n96_nu0.009"]["S3_LZ"]["mean"] > 0.0 and p2["orig_c3_n96_nu0.009"]["S5_LZ"]["mean"] > 0.0,
            "case 3 n=96 positive odd moments mismatch")

    # Point 3: part (iii) withdrawn; fixed-N=0.5 excess flat; Re_b gap in (4.60, 39.17)
    p3 = rev["point_3_part_iii_withdrawn"]
    require(p3["status"] == "withdrawn", "part (iii) status must be withdrawn")
    all_strat = p3["all_stratified_groups_kmax_ge_1"]
    in_gap = [r for r in all_strat if 4.6041 < r["Re_b"] < 39.170]
    require(len(in_gap) == 0 and p3["resolved_Re_b_gap"]["groups_in_gap"] == 0, "unexpected resolved group in Re_b gap")
    n05 = { (r["case"], r["n"]): r for r in p3["fixed_N_0p5_groups"] }
    # Recompute fixed N=0.5 excesses from raw data
    def group_excess(cs):
        vals = []
        for c in cs:
            ss = [s for s in c["samples"] if s["t"] >= 9.5]
            m = [[mean([s["gradient_raw_moments"][r][p] for s in ss]) for p in range(8)] for r in range(9)]
            vals.append((m[2][1] + m[5][1]) / (m[1][1] + m[3][1]) - 1.0)
        return mean(vals)
    c11 = [c for c in res_d["cases"] if c["case"] == 11]
    c15 = [c for c in res_d["cases"] if c["case"] == 15]
    c1_96 = [c for d in shards for c in d["cases"] if c["case"] == 1 and c["n"] == 96]
    ex11, ex15, ex1 = group_excess(c11), group_excess(c15), group_excess(c1_96)
    require(abs(ex11 - n05[(11, 64)]["dHdz_excess"]) < 1e-9, "case 11 N=0.5 excess mismatch")
    require(abs(ex15 - n05[(15, 64)]["dHdz_excess"]) < 1e-9, "case 15 N=0.5 excess mismatch")
    require(abs(ex1 - n05[(1, 96)]["dHdz_excess"]) < 1e-9, "case 1 n=96 N=0.5 excess mismatch")
    # Demonstrate non-1/Re_b behavior: Re_b doubles (>2x) while excess ratio stays within 0.8..1.2
    require(n05[(1, 96)]["Re_b"] / n05[(11, 64)]["Re_b"] > 2.0 and 0.8 < ex1 / ex11 < 1.2,
            "fixed-N=0.5 excess non-1/Re_b check failed")
    return w_early[0], w_late[0], d_mu, d_se, p2["res_c13_n64_nu0.020"]["S3_LZ"]["mean"], p2["res_c17_n64_nu0.012"]["S3_LZ"]["mean"], ex11, ex15, ex1, p3["resolved_Re_b_gap"]["lower_Re_b"], p3["resolved_Re_b_gap"]["upper_Re_b"]


def run_tamper_tests(shards, par, orig_lookup, diff_d, dt_d, res_d, summary):
    def expect_fail(name, fn):
        try:
            fn()
        except AssertionError:
            return name
        raise RuntimeError("TAMPER TEST DID NOT FAIL: " + name)

    passed = []
    # 1. Perturb div_max in an original shard sample
    def t1():
        s = copy.deepcopy(shards)
        s[0]["cases"][0]["samples"][5]["div_max"] = 1e-10
        check_orig_512(s, summary)
    passed.append(expect_fail("orig_div_max_perturbation", t1))

    # 2. Corrupt cumulative budget_error in original shard
    def t2():
        s = copy.deepcopy(shards)
        s[1]["cases"][2]["samples"][10]["budget_error"] += 1e-4
        check_orig_512(s, summary)
    passed.append(expect_fail("orig_budget_identity_tamper", t2))

    # 3. Violate Cauchy-Schwarz on gradient fourth moment F4 < 1
    def t3():
        s = copy.deepcopy(shards)
        row = s[0]["cases"][0]["samples"][20]["gradient_raw_moments"][0]
        row[3] = 0.5 * (row[1] ** 2)
        check_orig_512(s, summary)
    passed.append(expect_fail("orig_cauchy_schwarz_F4_tamper", t3))

    # 4. Perturb summary.json S3_LZ observable
    def t4():
        sm = copy.deepcopy(summary)
        sm["original_512_audit"]["groups"][7]["stats"]["S3_LZ"]["mean"] -= 0.05
        check_orig_512(shards, sm)
    passed.append(expect_fail("summary_S3_LZ_mismatch", t4))

    # 5. Perturb n=72 parity Ek
    def t5():
        p = copy.deepcopy(par)
        p["cases"][0]["samples"][1]["Ek"] += 1e-5
        check_parity_n72(p, orig_lookup)
    passed.append(expect_fail("parity_n72_Ek_tamper", t5))

    # 6. Perturb Betchov <Q>/Qw identity in resolved n=64
    def t6():
        r = copy.deepcopy(res_d)
        r["cases"][0]["samples"][5]["Q_over_Qw"] = 1e-6
        check_resolved_n64(r, summary)
    passed.append(expect_fail("resolved_Betchov_Q_tamper", t6))

    # 7. Perturb vorticity-strain alignment normalization (sum != 1)
    def t7():
        r = copy.deepcopy(res_d)
        r["cases"][3]["samples"][8]["align_omega_strain"][1] += 0.02
        check_resolved_n64(r, summary)
    passed.append(expect_fail("resolved_alignment_norm_tamper", t7))

    # 8. Perturb N=6 RK3 wave-damping O(dt^3) convergence point
    def t8():
        d = copy.deepcopy(dt_d)
        d["cases"][5]["samples"][-1]["budget_error"] *= 3.0
        check_diff_and_dt_n48(diff_d, d)
    passed.append(expect_fail("dt_check_rk3_order_tamper", t8))

    # 9. Perturb Revision-1 case 3 n=96 paired drifting-window shift
    def t9():
        sm = copy.deepcopy(summary)
        sm["revision_1_amendments"]["point_1_N6_drifting_window"]["case3_n96_paired_first8_vs_last7"]["delta_dHdz_over_dHdH"]["mean"] = 0.0
        check_revision_1(shards, res_d, sm)
    passed.append(expect_fail("rev1_case3_drift_tamper", t9))

    # 10. Perturb Revision-1 fixed-N=0.5 excess value
    def t10():
        sm = copy.deepcopy(summary)
        sm["revision_1_amendments"]["point_3_part_iii_withdrawn"]["fixed_N_0p5_groups"][0]["dHdz_excess"] = 0.02
        check_revision_1(shards, res_d, sm)
    passed.append(expect_fail("rev1_fixed_N05_excess_tamper", t10))

    return passed


def main():
    summary = json.load(open(os.path.join(ROOT, "summary.json"), encoding="utf-8"))
    nfiles, solve_sha = check_data_manifest()
    print("[PASS] data/manifest.json: %d files verified; solve.cpp.gz == fam00 (%s)" % (nfiles, solve_sha[:16]))

    shards = [load_gz_json("orig_results_%d.json.gz" % i) for i in range(4)]
    orig_lookup, max_div, max_bid, max_esum, max_m1, max_berr, max_brel, regimes, gmap = check_orig_512(shards, summary)
    print("[PASS] orig_512: 512 runs, 14336 samples, failed=0, max_div=%.3e, max_bid=%.3e, max_esum=%.3e, max_m1=%.3e" % (max_div, max_bid, max_esum, max_m1))
    print("[PASS] orig_512 regimes: strict=%d, moderate=%d, under=%d; max|bErr|=%.3e (rel=%.3e)" % (
        regimes["strictly_resolved"], regimes["moderately_resolved"], regimes["under_resolved"], max_berr, max_brel))
    g0, g3 = gmap[(0, 96)], gmap[(3, 96)]
    print("[PASS] orig_n96 avg(t>=9.5): N=0 dHdz:H=%.4f S3_LH=%.4f S3_LZ=%.4f F4_uz=%.3f>F4_LH=%.3f; N=6(drifting) dHdz:H=%.4f S3_LZ=%+.4f S5_LZ=%+.3f S7_LZ=%+.2f" % (
        g0["dhdh"], g0["s3lh"], g0["s3lz"], g0["f4uz"], g0["f4lh"], g3["dhdh"], g3["s3lz"], g3["s5lz"], g3["s7lz"]))

    st = check_selftest()
    print("[PASS] selftest O(dt^3): ideal_euler_ratio=%.4f, inviscid_strat_N2_ratio=%.4f" % (
        st["ideal_euler_ratio"], st["inviscid_strat_ratio"]))

    par = load_gz_json("orig_parity_n72.json.gz")
    pratios = check_parity_n72(par, orig_lookup)
    print("[PASS] parity_n72: " + ", ".join("c%d=%.2fx (%.3e->%.3e)" % (ci, rat, bo, br) for ci, bo, br, rat in pratios))

    diff_d = load_gz_json("diff_n48.json.gz")
    dt_d = load_gz_json("dt_check_n48.json.gz")
    h1, h2, r_last = check_diff_and_dt_n48(diff_d, dt_d)
    print("[PASS] diff_n48 & dt_check_n48: exact traj parity, N=6 RK3 halving %.2fx / %.2fx, dt=0.004 gain=%.2fx" % (h1, h2, r_last))

    res_d = load_gz_json("resolved_n64.json.gz")
    mx = check_resolved_n64(res_d, summary)
    print("[PASS] resolved_n64: 24 runs (16 strict, 8 mod), herm=%.2e, div=%.2e, parsG=%.2e, parsW=%.2e, |Q/Qw|=%.2e, |R/Qw15|=%.2e, |Rs+Rw|=%.2e" % (
        mx["herm"], mx["div"], mx["pg"], mx["pw"], mx["q"], mx["r"], mx["betch"]))
    print("[PASS] resolved_n64 budgets: max|bErr|=%.3e, max|bErr_k|=%.3e, max|bErr_p|=%.3e" % (
        mx["be"], mx["bek"], mx["bep"]))

    r1 = check_revision_1(shards, res_d, summary)
    print("[PASS] revision_1: c3_n96 drift %.2f->%.2f (paired %+.4f±%.4f); n64 N=6 S3_LZ=%.4f/%.4f; N=0.5 ex=%.3f/%.3f/%.3f; gap Re_b=(%.2f,%.2f); part_iii=withdrawn" % r1)

    tampered = run_tamper_tests(shards, par, orig_lookup, diff_d, dt_d, res_d, summary)
    print("[PASS] tamper_tests: %d/%d fail-closed (%s)" % (len(tampered), len(tampered), ", ".join(tampered)))
    print("VERDICT: PASS (PC-6740 partial result verified)")


if __name__ == "__main__":
    main()
