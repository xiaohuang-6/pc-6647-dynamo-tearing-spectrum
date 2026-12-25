#!/usr/bin/env python3
"""Pure-stdlib verification suite for PC-6647 partial-result package."""

import collections
import copy
import gzip
import hashlib
import json
import math
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
EXPECTED_ORIG_SOLVE_SHA256 = "098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def sha256_gz_content(path):
    h = hashlib.sha256()
    with gzip.open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def load_gz_json(name):
    with gzip.open(os.path.join(DATA, name), "rt", encoding="utf-8") as f:
        return json.load(f)


def sem(xs):
    return statistics.stdev(xs) / math.sqrt(len(xs)) if len(xs) > 1 else 0.0


def ols_slope(xs, ys):
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def solve_3x3(A, b):
    M = [A[i][:] + [b[i]] for i in range(3)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        for r in range(3):
            if r == col:
                continue
            f = M[r][col] / M[col][col]
            for c in range(col, 4):
                M[r][c] -= f * M[col][c]
    return [M[i][3] / M[i][i] for i in range(3)]


def quad_curvature_test(ks, vals):
    xs = [math.log(k) for k in ks]
    ys = [math.log(v) for v in vals]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    u = [x - mx for x in xs]
    a1 = sum(ui * (yi - my) for ui, yi in zip(u, ys)) / sum(ui * ui for ui in u)
    A = [[sum(ui ** (p + q) for ui in u) for q in range(3)] for p in range(3)]
    b = [sum((ui ** p) * yi for ui, yi in zip(u, ys)) for p in range(3)]
    c0, c1, c2 = solve_3x3(A, b)
    sse_lin = sum((yi - (my + a1 * ui)) ** 2 for ui, yi in zip(u, ys))
    sse_quad = sum((yi - (c0 + c1 * ui + c2 * ui * ui)) ** 2 for ui, yi in zip(u, ys))
    return a1, c2, sse_quad / sse_lin


def shell_counts(n):
    kmax = (n - 1) // 3
    cnt = collections.Counter()
    for x in range(-kmax, kmax + 1):
        for y in range(-kmax, kmax + 1):
            for z in range(-kmax, kmax + 1):
                if x == 0 and y == 0 and z == 0:
                    continue
                cnt[round(math.sqrt(x * x + y * y + z * z))] += 1
    return cnt


def assert_close(a, b, tol, msg):
    assert abs(a - b) <= tol, f"{msg}: {a} vs {b} (diff={abs(a - b):.3e} > {tol:.3e})"


def check_data_manifest(override_orig_sha=None):
    manifest = json.load(open(os.path.join(DATA, "manifest.json"), "r", encoding="utf-8"))
    for rel, meta in sorted(manifest["files"].items()):
        fp = os.path.join(DATA, rel)
        assert os.path.isfile(fp), f"Missing data file: {rel}"
        assert os.path.getsize(fp) == meta["bytes"], f"Size mismatch: {rel}"
        assert sha256_file(fp) == meta["sha256"], f"SHA-256 mismatch: {rel}"
    orig_sha = override_orig_sha if override_orig_sha is not None else sha256_gz_content(os.path.join(DATA, "solve.cpp.gz"))
    assert orig_sha == EXPECTED_ORIG_SOLVE_SHA256, f"Unexpected solve.cpp SHA-256: {orig_sha}"
    fix_sha = sha256_gz_content(os.path.join(DATA, "solve_fixed.cpp.gz"))
    return len(manifest["files"]), orig_sha, fix_sha


def check_selftest(summary_st):
    lines = [json.loads(line) for line in open(os.path.join(DATA, "selftest_output.txt"), encoding="utf-8") if line.strip()]
    by = {x["test"]: x for x in lines}
    ideal = by["ideal_mhd_n24_T0.4"]
    assert_close(ideal["ratio"], 8.0, 0.05, "Ideal MHD O(dt^3) ratio")
    assert ideal["herm_max"] < 1e-14
    assert abs(ideal["nl_energy_err"]) < 1e-14
    assert abs(ideal["dHc"]) < 1e-7
    assert abs(ideal["dHm"]) < 1e-7

    det = by["det_mhd_n24_Pm2_T0.8"]
    assert_close(det["fe_ratio"], 2.0, 0.02, "Det MHD FE O(dt) ratio")
    assert_close(det["rk3_ratio"], 8.0, 0.02, "Det MHD RK3 O(dt^3) ratio")
    assert det["rk3_gain_dt0.01"] > 500.0
    assert det["rk3_gain_dt0.005"] > 2000.0
    assert det["traj_dE"] == 0.0

    fm = by["forced_mhd_n24_Pm2_T0.45"]
    assert fm["rk3_gain"] > 35.0
    assert fm["dEk"] == 0.0 and fm["dEb"] == 0.0

    dn = by["diag_n24"]
    assert dn["div_u_max"] < 1e-14 and dn["div_b_max"] < 1e-14
    assert dn["herm_max"] < 1e-14 and abs(dn["nl_energy_err"]) < 1e-14
    assert_close(dn["eps_nu_k"], dn["eps_nu_x"], 1e-10, "diag_n24 Parseval u")
    assert_close(dn["eps_eta_k"], dn["eps_eta_x"], 1e-10, "diag_n24 Parseval b")
    assert dn["vec_id_err"] < 1e-14

    assert_close(ideal["ratio"], summary_st["ideal_mhd_n24_T0.4"]["ratio"], 1e-9, "summary ideal ratio")
    assert_close(det["rk3_ratio"], summary_st["det_mhd_n24_Pm2_T0.8"]["rk3_ratio"], 1e-9, "summary det rk3 ratio")
    return ideal, det, fm


def check_orig_shard_invariants(shards):
    groups = collections.defaultdict(list)
    total = 0
    max_div = 0.0
    max_berr = 0.0
    max_rel = 0.0
    max_id_err = 0.0
    max_eu_err = 0.0
    max_eb_err = 0.0
    max_tb_err = 0.0
    for shard_id, d in enumerate(shards):
        assert d["problem"] == "PC-6647"
        assert d["task"] == shard_id
        assert d["failed"] == 0
        assert len(d["cases"]) == 128
        for c in d["cases"]:
            assert not c.get("failed", False)
            assert c["reached_target"] is True
            assert len(c["samples"]) == 28
            groups[(c["case"], c["n"])].append(c)
            total += 1
            for s in c["samples"]:
                assert s["div_max"] < 1e-14, f"div_max violation: {s['div_max']}"
                max_div = max(max_div, s["div_max"])
                be = s["budget_error"]
                max_berr = max(max_berr, abs(be))
                if s["input"] > 0:
                    max_rel = max(max_rel, abs(be) / s["input"])
                id_err = abs(be - (s["Ek"] + s["Eb"] + s["Ep"] - c["initial"] - s["input"]
                                   + s["viscous"] + s["ohmic"] + s["anisotropic"] + s["drag"]))
                assert id_err < 1e-7, f"budget_error identity violation: {id_err}"
                max_id_err = max(max_id_err, id_err)
                eu_err = abs(sum(s["Eu_k"]) - s["Ek"]) / max(s["Ek"], 1e-30)
                eb_err = abs(sum(s["Eb_k"]) - s["Eb"]) / max(s["Eb"], 1e-30)
                tb_err = abs(sum(s["Tb_k"]) - s["stretch_work"]) / max(abs(s["stretch_work"]), 1e-10)
                assert eu_err < 1e-6, f"Eu_k sum violation: {eu_err}"
                assert eb_err < 1e-6, f"Eb_k sum violation: {eb_err}"
                assert tb_err < 1e-6, f"Tb_k sum violation: {tb_err}"
                max_eu_err = max(max_eu_err, eu_err)
                max_eb_err = max(max_eb_err, eb_err)
                max_tb_err = max(max_tb_err, tb_err)
    assert total == 512 and len(groups) == 16
    return groups, {
        "max_div": max_div, "max_berr": max_berr, "max_rel": max_rel,
        "max_id_err": max_id_err, "max_eu_err": max_eu_err,
        "max_eb_err": max_eb_err, "max_tb_err": max_tb_err,
    }


def check_original_physics(groups, summary_orig):
    cnt_map = {72: shell_counts(72), 96: shell_counts(96)}
    res_counts = collections.Counter()
    mcorr_map = {}
    for (ci, n), cs in sorted(groups.items()):
        assert len(cs) == 32
        nu, eta = cs[0]["nu"], cs[0]["eta"]
        Pm = nu / eta
        kmax = (n - 1) // 3
        sg = summary_orig["groups"][f"c{ci}_n{n}"]
        rep_eb, rep_ek, rep_g, rep_vis, rep_ohm, rep_ebb = [], [], [], [], [], []
        nbin = len(cs[0]["samples"][0]["Eb_k"])
        sb_acc = [0.0] * nbin
        stb_acc = [0.0] * nbin
        ns = 0
        for c in cs:
            ss = c["samples"][19:]
            ts = [s["t"] for s in ss]
            rep_eb.append(statistics.mean(s["Eb"] for s in ss))
            rep_ek.append(statistics.mean(s["Ek"] for s in ss))
            rep_g.append(ols_slope(ts, [math.log(s["Eb"]) for s in ss]))
            dt_tot = ss[-1]["t"] - ss[0]["t"]
            rep_vis.append((ss[-1]["viscous"] - ss[0]["viscous"]) / dt_tot)
            rep_ohm.append((ss[-1]["ohmic"] - ss[0]["ohmic"]) / dt_tot)
            rep_ebb.append(statistics.mean(2.0 * eta * sum(k * k * v for k, v in enumerate(s["Eb_k"])) for s in ss))
            for s in ss:
                for k in range(nbin):
                    sb_acc[k] += s["Eb_k"][k]
                    stb_acc[k] += s["Tb_k"][k]
                ns += 1
        sb = [x / ns for x in sb_acc]
        stb = [x / ns for x in stb_acc]
        mcorr_map[(ci, n)] = [0.0] + [sb[k] / (cnt_map[n][k] / (4.0 * math.pi * k * k)) for k in range(1, kmax + 1)]
        Eb = statistics.mean(rep_eb)
        Ek = statistics.mean(rep_ek)
        vis_r = statistics.mean(rep_vis)
        ohm_r = statistics.mean(rep_ohm)
        g_late = statistics.mean(rep_g)
        keta_u = (vis_r / nu ** 3) ** 0.25
        keta_b = keta_u * math.sqrt(Pm)
        km_kb = kmax / keta_b
        rcls = "resolved" if km_kb >= 1.2 else ("marginal" if km_kb >= 1.0 else "under_resolved")
        res_counts[rcls] += 1
        assert_close(Eb, sg["Eb"], 1e-5, f"c{ci}_n{n} Eb")
        assert_close(Ek, sg["Ek"], 1e-5, f"c{ci}_n{n} Ek")
        assert_close(g_late, sg["gamma_late_t25_35"], 1e-5, f"c{ci}_n{n} gamma_late")
        assert_close(km_kb, sg["kmax_over_keta_b"], 1e-3, f"c{ci}_n{n} km/kb")
        assert rcls == sg["resolution_class"]
        if ci >= 4 and n == 96:
            for k in (15, 20, 25, 30):
                bal = stb[k] / (2.0 * eta * k * k * sb[k])
                assert_close(bal, 1.0, 0.04, f"c{ci}_n96 spectral balance k={k}")
        if ci == 0 and n == 96:
            # Verify exponential-growth interval-end vs interval-average lag explains Eb_bin(t_i+dt)/dOhm_dt_i > 1
            ebb_end_vals, ohm_int_vals = [], []
            for c in cs:
                ss_full = c["samples"]
                for s1, s2 in zip(ss_full[15:-1], ss_full[16:]):
                    dt_i = s2["t"] - s1["t"]
                    ohm_int_vals.append((s2["ohmic"] - s1["ohmic"]) / dt_i)
                    ebb_end_vals.append(2.0 * eta * sum(k * k * v for k, v in enumerate(s2["Eb_k"])))
            ebb_ratio = statistics.mean(ebb_end_vals) / statistics.mean(ohm_int_vals)
            dt_s = 1.25
            lag = math.exp(g_late * dt_s) * g_late * dt_s / (math.exp(g_late * dt_s) - 1.0)
            assert_close(ebb_ratio, 0.995 * lag, 0.01, "c0 exp lag factor")
            assert g_late / sem(rep_g) > 15.0  # strongly non-stationary

    assert res_counts["resolved"] == 1 and res_counts["marginal"] == 1 and res_counts["under_resolved"] == 14

    # Verify curvature refutation across all c4..c7 n=96 windows
    for ci in (4, 5, 6, 7):
        m96 = mcorr_map[(ci, 96)]
        for ka, kb in [(6, 12), (8, 16), (10, 20), (12, 24), (15, 28)]:
            a1, c2, sse_ratio = quad_curvature_test(list(range(ka, kb + 1)), [m96[k] for k in range(ka, kb + 1)])
            assert sse_ratio < 0.06, f"Expected strong curvature c{ci} [{ka},{kb}]: {sse_ratio}"
            if ka >= 8:
                assert c2 < -0.4, f"Expected concave-down curvature c{ci} [{ka},{kb}]: {c2}"
    return res_counts


def check_diff_and_parity(shards, summary):
    oq = load_gz_json("orig_quick_n24.json.gz")["cases"][0]
    fe24 = load_gz_json("diff_fe_n24_c4.json.gz")
    rk24 = load_gz_json("diff_rk3_n24_c4.json.gz")
    for i in range(3):
        assert abs(oq["samples"][i]["Ek"] - fe24["samples"][i]["Ek"]) < 1e-9
        assert abs(oq["samples"][i]["Eb"] - fe24["samples"][i]["Eb"]) < 1e-9
        assert fe24["samples"][i]["Ek"] == rk24["samples"][i]["Ek"]
        assert fe24["samples"][i]["Eb"] == rk24["samples"][i]["Eb"]
    gain24 = abs(fe24["samples"][-1]["budget_error"]) / abs(rk24["samples"][-1]["budget_error"])
    assert gain24 > 40.0
    assert_close(gain24, summary["diff_n24"]["rk3_gain"], 0.05, "diff_n24 gain")

    par = load_gz_json("parity_n72.json.gz")
    for ci in (4, 5, 6, 7):
        task, j = ci // 2, 64 + (ci % 2)
        sa = shards[task]["cases"][j]["samples"][1]
        sf = [r for r in par["runs"] if r["label"] == f"c{ci}_fe"][0]["samples"][1]
        sr = [r for r in par["runs"] if r["label"] == f"c{ci}_rk3"][0]["samples"][1]
        assert abs(sa["Ek"] - sr["Ek"]) < 1e-9
        assert abs(sa["Eb"] - sr["Eb"]) < 1e-9
        assert_close(sa["budget_error"], sf["budget_error"], 1e-7, f"parity c{ci} fe berr")
        assert abs(sr["budget_error"]) < abs(sf["budget_error"]) / 10.0

    damp = {r["label"]: r["samples"][-1]["budget_error"] for r in load_gz_json("rk3_damp_n48.json.gz")["runs"]}
    assert_close(abs(damp["pm8_d_fe_012"]) / abs(damp["pm8_d_fe_006"]), 2.0, 0.05, "damp FE ratio")
    assert_close(abs(damp["pm8_d_fe_006"]) / abs(damp["pm8_d_fe_003"]), 2.0, 0.05, "damp FE ratio 2")
    assert_close(abs(damp["pm8_d_rk_012"]) / abs(damp["pm8_d_rk_006"]), 8.0, 0.05, "damp RK ratio")
    assert_close(abs(damp["pm8_d_rk_006"]) / abs(damp["pm8_d_rk_003"]), 8.0, 0.05, "damp RK ratio 2")

    wf = {r["label"]: r["samples"][-1]["budget_error"] for r in load_gz_json("why_rk3_forced.json.gz")["runs"]}
    r1 = abs(wf["f_pm1_rk_010"]) / abs(wf["f_pm1_rk_005"])
    r8 = abs(wf["f_pm8_rk_010"]) / abs(wf["f_pm8_rk_005"])
    assert 7.0 < r1 < 8.5 and 7.0 < r8 < 8.5, f"Forced RK3 O(dt^3) check failed: {r1}, {r8}"
    assert abs(wf["f_pm8_rk_010"]) / abs(wf["f_pm1_rk_010"]) > 5.0
    return gain24, r1, r8


def check_fixed_runs(fixed_payloads, summary_fixed):
    by = {}
    for d in fixed_payloads:
        assert d["failed"] == 0
        for r in d["runs"]:
            by[r["label"]] = r
    assert len(by) == 16
    max_pe_u = 0.0
    max_pe_b = 0.0
    max_vec = 0.0
    max_nl = 0.0
    max_div_u = 0.0
    max_div_b = 0.0
    max_herm = 0.0
    for lbl, r in sorted(by.items()):
        gs = [s for s in r["samples"] if "k_parallel" in s]
        assert len(gs) >= 3
        for s in gs:
            pe_u = abs(s["eps_nu_k"] - s["eps_nu_x"]) / s["eps_nu_k"]
            pe_b = abs(s["eps_eta_k"] - s["eps_eta_x"]) / s["eps_eta_k"]
            assert pe_u < 1e-10, f"{lbl} Parseval u failed: {pe_u}"
            assert pe_b < 1e-10, f"{lbl} Parseval b failed: {pe_b}"
            assert s["vec_id_err"] < 1e-14, f"{lbl} vec_id_err failed: {s['vec_id_err']}"
            assert abs(s["nl_energy_err"]) < 1e-13, f"{lbl} nl_energy_err failed: {s['nl_energy_err']}"
            assert s["div_u_max"] < 1e-14 and s["div_b_max"] < 1e-14
            assert s["herm_max"] < 1e-14
            max_pe_u = max(max_pe_u, pe_u)
            max_pe_b = max(max_pe_b, pe_b)
            max_vec = max(max_vec, s["vec_id_err"])
            max_nl = max(max_nl, abs(s["nl_energy_err"]))
            max_div_u = max(max_div_u, s["div_u_max"])
            max_div_b = max(max_div_b, s["div_b_max"])
            max_herm = max(max_herm, s["herm_max"])
        kpar = statistics.mean(s["k_parallel"] for s in gs)
        kbxj = statistics.mean(s["k_BxJ"] for s in gs)
        assert_close(kbxj / kpar, summary_fixed[lbl]["fold_aspect_BxJ_par"], 1e-3, f"{lbl} fold_aspect")
        assert_close(statistics.mean(s["Eb"] for s in gs), summary_fixed[lbl]["Eb"], 1e-5, f"{lbl} Eb")

    # Verify DNS-resolved n=96 suite (k_max/k_eta_b >= 1.20) & monotonic aspect-ratio growth vs under-resolved collapse
    asps_res = [summary_fixed[f"r96_pm{p}_r0"]["fold_aspect_BxJ_par"] for p in (1, 2, 4, 8)]
    assert asps_res == sorted(asps_res) and asps_res[0] < asps_res[-1]
    for p in (1, 2, 4, 8):
        rr = summary_fixed[f"r96_pm{p}_r0"]
        assert rr["kmax_over_keta_b"] >= 1.20
        assert rr["tail_k2b_gt_kmax"] < 0.07
        assert rr["S_fold"] < 100.0

    asps_under = [summary_fixed[f"orig72_c{c}_r0"]["fold_aspect_BxJ_par"] for c in (5, 6, 7)]
    assert asps_under == sorted(asps_under, reverse=True)
    # Check cancellation on orig72_c7
    assert abs(by["orig72_c7_fe"]["samples"][-1]["budget_error"]) < abs(by["orig72_c7_r0"]["samples"][-1]["budget_error"])
    return {
        "max_pe_u": max_pe_u, "max_pe_b": max_pe_b, "max_vec": max_vec,
        "max_nl": max_nl, "max_div_u": max_div_u, "max_div_b": max_div_b,
        "max_herm": max_herm, "asps_res": asps_res, "asps_under": asps_under,
    }


def run_tamper_tests(shards, fixed_payloads, summary):
    def must_fail(fn, name):
        try:
            fn()
        except AssertionError:
            return name
        raise RuntimeError(f"Tamper test FAILED to trigger: {name}")

    results = []
    # 1. Corrupt solve.cpp SHA-256
    results.append(must_fail(lambda: check_data_manifest(override_orig_sha="0" * 64), "T1_bad_solve_sha256"))
    # 2. Corrupt budget_error in orig_results_0
    s_bad = copy.deepcopy(shards)
    s_bad[0]["cases"][0]["samples"][0]["budget_error"] += 1e-4
    results.append(must_fail(lambda: check_orig_shard_invariants(s_bad), "T2_orig_budget_identity"))
    # 3. Corrupt Eu_k sum in orig_results_0
    s_bad = copy.deepcopy(shards)
    s_bad[0]["cases"][0]["samples"][0]["Eu_k"][1] += 1e-3
    results.append(must_fail(lambda: check_orig_shard_invariants(s_bad), "T3_orig_Eu_k_sum"))
    # 4. Corrupt div_max in orig_results_3
    s_bad = copy.deepcopy(shards)
    s_bad[3]["cases"][0]["samples"][0]["div_max"] = 1e-5
    results.append(must_fail(lambda: check_orig_shard_invariants(s_bad), "T4_orig_div_max"))
    # 5. Corrupt eps_eta_x in resolved_n96
    f_bad = copy.deepcopy(fixed_payloads)
    f_bad[1]["runs"][0]["samples"][-1]["eps_eta_x"] *= 1.01
    results.append(must_fail(lambda: check_fixed_runs(f_bad, summary["fixed_runs"]), "T5_fixed_parseval_b"))
    # 6. Corrupt vec_id_err in resolved_n96
    f_bad = copy.deepcopy(fixed_payloads)
    f_bad[1]["runs"][0]["samples"][-1]["vec_id_err"] = 1e-6
    results.append(must_fail(lambda: check_fixed_runs(f_bad, summary["fixed_runs"]), "T6_fixed_vec_id"))
    # 7. Corrupt nl_energy_err in resolved_n96
    f_bad = copy.deepcopy(fixed_payloads)
    f_bad[1]["runs"][0]["samples"][-1]["nl_energy_err"] = 1e-6
    results.append(must_fail(lambda: check_fixed_runs(f_bad, summary["fixed_runs"]), "T7_fixed_nl_energy"))
    # 8. Corrupt summary.json fold_aspect_BxJ_par
    sum_bad = copy.deepcopy(summary["fixed_runs"])
    sum_bad["r96_pm8_r0"]["fold_aspect_BxJ_par"] += 0.1
    results.append(must_fail(lambda: check_fixed_runs(fixed_payloads, sum_bad), "T8_summary_cross_check"))
    return results


def main():
    summary = json.load(open(os.path.join(ROOT, "summary.json"), "r", encoding="utf-8"))
    nfiles, orig_sha, fix_sha = check_data_manifest()
    assert orig_sha == summary["shared_fam00_orig_solve_sha256"]
    assert fix_sha == summary["solve_fixed_sha256"]
    ideal, det, fm = check_selftest(summary["selftest"])

    shards = [load_gz_json(f"orig_results_{i}.json.gz") for i in range(4)]
    groups, orig_inv = check_orig_shard_invariants(shards)
    res_counts = check_original_physics(groups, summary["original_512"])
    gain24, r1, r8 = check_diff_and_parity(shards, summary)

    fixed_payloads = [load_gz_json("local_n72.json.gz"), load_gz_json("resolved_n96.json.gz")]
    fx = check_fixed_runs(fixed_payloads, summary["fixed_runs"])
    tampers = run_tamper_tests(shards, fixed_payloads, summary)

    print("PC-6647 VERIFICATION PASSED")
    print(f"data_manifest_files={nfiles}")
    print(f"orig_solve_sha256={orig_sha}")
    print(f"solve_fixed_sha256={fix_sha}")
    print(f"selftest_ideal_ratio={ideal['ratio']:.6f} det_fe_ratio={det['fe_ratio']:.6f} det_rk3_ratio={det['rk3_ratio']:.6f} det_rk3_gain_dt0.005={det['rk3_gain_dt0.005']:.2f}x")
    print(f"diff_n24_rk3_gain={gain24:.2f}x forced_n48_rk3_dt_ratio_pm1={r1:.4f} forced_n48_rk3_dt_ratio_pm8={r8:.4f}")
    print(f"orig_512: total=512 failed=0 not_reached=0 max_div={orig_inv['max_div']:.3e} max_abs_berr={orig_inv['max_berr']:.3e} max_rel_berr={orig_inv['max_rel']:.3e} max_id_err={orig_inv['max_id_err']:.3e}")
    print(f"orig_512_sum_errs: Eu_k={orig_inv['max_eu_err']:.3e} Eb_k={orig_inv['max_eb_err']:.3e} Tb_k={orig_inv['max_tb_err']:.3e}")
    print(f"orig_16_groups_by_keta_b: resolved={res_counts['resolved']} marginal={res_counts['marginal']} under_resolved={res_counts['under_resolved']}")
    print(f"fixed_16_runs: max_parseval_u={fx['max_pe_u']:.3e} max_parseval_b={fx['max_pe_b']:.3e} max_vec_id={fx['max_vec']:.3e} max_nl_err={fx['max_nl']:.3e} max_div_u={fx['max_div_u']:.3e} max_div_b={fx['max_div_b']:.3e} max_herm={fx['max_herm']:.3e}")
    print(f"r96_resolved_fold_aspect_Pm1_2_4_8={[round(x, 4) for x in fx['asps_res']]}")
    print(f"orig72_under_fold_aspect_c5_6_7={[round(x, 4) for x in fx['asps_under']]}")
    print(f"tamper_tests_passed={len(tampers)}/{len(tampers)} ({','.join(tampers)})")


if __name__ == "__main__":
    main()
