#!/usr/bin/env python3
"""Independent verification and 14-test tamper suite for PC-000819."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np

sys.dont_write_bytecode = True


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_gz_raw(p: Path) -> str:
    h = hashlib.sha256()
    with gzip.open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compile_solver(cpp_path: Path, out_bin: Path) -> None:
    cmd = [
        "g++", "-O3", "-std=c++17",
        "-Wall", "-Wextra", "-Wpedantic", "-Werror",
        str(cpp_path), "-o", str(out_bin),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise AssertionError(f"Strict C++17 compile failed:\n{proc.stderr}")


def run_all_checks(root: Path, prebuilt_bin: Path | None = None) -> dict:
    # Load exact_markov from root/src
    import importlib.util
    spec = importlib.util.spec_from_file_location("exact_markov", root / "src" / "exact_markov.py")
    assert spec and spec.loader
    em = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(em)

    # 1. Archive manifest & SHA-256 verification
    arch_dir = root / "archive"
    data_dir = root / "data"
    am = json.loads((data_dir / "archive_manifest.json").read_text())
    assert am["problem"] == "PC-000819"
    assert am["total_rows"] == 16384
    for fname in ("solve.cpp", "README.md", "problem.json"):
        p = arch_dir / fname
        ent = am["files"][fname]
        assert p.stat().st_size == ent["bytes"], f"size mismatch: {fname}"
        assert sha256_file(p) == ent["sha256"], f"sha256 mismatch: {fname}"
    for i in range(4):
        fname = f"results_{i}.json.gz"
        p = arch_dir / fname
        ent = am["files"][fname]
        assert p.stat().st_size == ent["gz_bytes"], f"gz size mismatch: {fname}"
        assert sha256_file(p) == ent["gz_sha256"], f"gz sha256 mismatch: {fname}"
        assert sha256_gz_raw(p) == ent["uncompressed_sha256"], f"raw sha256 mismatch: {fname}"

    # 2. Load and audit all 16,384 archived rows
    YEARS = 64
    AREAS = np.array([(0.7 + 0.25 * (b % 3)) * 1.0e7 for b in range(6)], dtype=np.float64)
    P_VAL = {0: 0.04, 1: 0.07}
    seeds = np.full((8, 2048, 6), np.nan)
    storms = np.full((8, 2048, 6), np.nan)
    delays = np.full((8, 2048, 6), np.nan)
    arch_rows = {}
    seen = set()
    for task in range(4):
        with gzip.open(arch_dir / f"results_{task}.json.gz", "rt", encoding="utf-8") as fh:
            d = json.load(fh)
        assert d["problem"] == "PC-819", f"bad problem {d['problem']}"
        assert d["task"] == task, f"bad task {d['task']}"
        assert d["requested"] == 4096 and d["failed"] == 0, f"bad counts task {task}"
        assert len(d["cases"]) == 4096, f"emitted != 4096 on task {task}"
        for r in d["cases"]:
            c, rep = int(r["case"]), int(r["rep"])
            assert c in (2 * task, 2 * task + 1) and 0 <= rep < 2048
            assert (c, rep) not in seen
            seen.add((c, rep))
            s = np.asarray(r["annualSeeds"], dtype=np.float64)
            n = np.asarray(r["annualStorms"], dtype=np.float64)
            dt = np.asarray(r["delayDays"], dtype=np.float64)
            assert s.shape == (6,) and n.shape == (6,) and dt.shape == (6,)
            assert np.all(np.isfinite(s)) and np.all(np.isfinite(n)) and np.all(np.isfinite(dt))
            assert np.all(np.abs(s * YEARS - np.round(s * YEARS)) < 1e-6), "non-integer seed count"
            assert np.all(np.abs(n * YEARS - np.round(n * YEARS)) < 1e-6), "non-integer storm count"
            assert np.all(n >= 0.0) and np.all(n <= s + 1e-12), "annualStorms > annualSeeds"
            for b in range(6):
                if n[b] == 0.0:
                    assert dt[b] == 0.0, "nonzero delay with zero storms"
                else:
                    assert 0.25 - 1e-9 <= dt[b] <= 12.0 + 1e-9, f"delayDays OOB: {dt[b]}"
            seeds[c, rep] = s
            storms[c, rep] = n
            delays[c, rep] = dt
            arch_rows[(c, rep)] = r
    assert len(seen) == 16384

    # 3. Compile portable ISO C++17 solver & run quick + legacy replay + fixed-seed check
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        if prebuilt_bin is None:
            exe = tdp / "solve_fixed"
            compile_solver(root / "src" / "solve_fixed.cpp", exe)
        else:
            exe = prebuilt_bin

        qpath = tdp / "quick.json"
        subprocess.run([str(exe), "--quick", "--out", str(qpath)], check=True)
        qd = json.loads(qpath.read_text())
        assert qd["emitted"] == 8 and qd["failed"] == 0 and qd["seed_mode"] == "fixed"

        # Deterministic repeat on --quick
        qpath2 = tdp / "quick2.json"
        subprocess.run([str(exe), "--quick", "--out", str(qpath2)], check=True)
        assert qpath.read_bytes() == qpath2.read_bytes(), "non-deterministic quick output"

        # Live bit-exact legacy replay across all 8 cases x 8 reps = 64 full 64-year trajectories
        max_replay_err = 0.0
        for c in range(8):
            lp = tdp / f"leg_{c}.json"
            subprocess.run([str(exe), "--case", str(c), "--rep-start", "0", "--rep-count", "8",
                            "--seed-mode", "legacy", "--out", str(lp)], check=True)
            ld = json.loads(lp.read_text())
            for r in ld["cases"]:
                ar = arch_rows[(int(r["case"]), int(r["rep"]))]
                for key in ("annualSeeds", "annualStorms", "delayDays"):
                    err = max(abs(a - b) for a, b in zip(r[key], ar[key]))
                    max_replay_err = max(max_replay_err, err)
        assert max_replay_err == 0.0, f"legacy replay mismatch: {max_replay_err}"

    # Verify stored full replay summary & seed collision audit
    rep_sum = json.loads((data_dir / "legacy_replay_summary.json").read_text())
    assert rep_sum["archive_rows_total"] == 16384
    assert rep_sum["exact_value_matches"] == rep_sum["replayed_rows"]
    assert rep_sum["max_abs_seed_err"] == 0.0
    assert rep_sum["max_abs_storm_err"] == 0.0
    assert rep_sum["max_abs_delay_err"] == 0.0

    seed_aud = json.loads((data_dir / "fixed_seed_audit.json").read_text())
    corr_arch_01 = float(np.corrcoef(seeds[0, :, 0], seeds[1, :, 0])[0, 1])
    assert abs(corr_arch_01 - seed_aud["archive_2048_corr_S0_c0_c1"]) < 1e-12

    # 4. Theorem 1 checks: shift invariance, basin/supply scaling, Fano~1, delay invariance
    th = json.loads((data_dir / "theory_results.json").read_text())
    shift_live = em.verify_shift_invariance()
    assert shift_live["sum_f_exact_err"] < 1e-12
    assert shift_live["max_sorted_perm_err"] < 1e-13
    assert abs(shift_live["sum_f_nh"] - th["shift_invariance"]["sum_f_nh"]) < 1e-12

    # Clamped OU stationary distribution check
    ou_live = em.clamped_ou_stationary(8, 16)
    assert ou_live["max_row_sum_err"] < 1e-12
    assert ou_live["mean"] < 0.85 - 1e-3
    assert abs(ou_live["mean"] - th["clamped_ou_stationary"]["mean"]) < 1e-12
    assert abs(ou_live["p_atom_1"] - th["clamped_ou_stationary"]["p_atom_1"]) < 1e-12

    # Theorem 2 deterministic threshold checks
    det_live = em.deterministic_thresholds()
    assert abs(det_live["gamma_inf"] - 0.068) < 1e-15
    assert abs(th["deterministic_thresholds"]["gamma_inf"] - 0.068) < 1e-12
    assert det_live["regimes"]["d-1_winter_f0"]["max_gamma_M1_S5"] < 0.0
    assert th["extreme_season_p2"]["sym_diff_d-1_f1_vs_d+2_f0"] < 1e-14
    for sub_k, sub_v in th["dt_refinement_d0"].items():
        assert sub_v["km_max_row_sum_err"] < 1e-11, f"dt_ref under-resolved {sub_k}: {sub_v['km_max_row_sum_err']}"
    assert abs(
        det_live["regimes"]["d-1_peak_f1"]["S_crit_inf_M085"]
        - th["deterministic_thresholds"]["regimes"]["d-1_peak_f1"]["S_crit_inf_M085"]
    ) < 1e-10

    # Live Feynman-Kac verification against stored fine theory & 16,384-row archive
    fk_check_cfg = dict(n_theta=10, v_panels=3, v_order=10, m_panels=2, m_order=10, s_panels=2, s_order=8)
    max_fk_live_rel = 0.0
    max_arch_z = 0.0
    max_ratio_z = 0.0
    fano_n_vals = []
    n_totals = {}
    d_means = {}
    for c in range(8):
        a, b_ctrl = c % 4, c // 4
        delta, p = a - 1, P_VAL[b_ctrl]
        n_glob = storms[c].sum(axis=1)
        n_mean = float(n_glob.mean())
        n_se = float(n_glob.std(ddof=1) / math.sqrt(2048.0))
        W = storms[c] * YEARS
        n_tot = float(W.sum())
        n_totals[c] = n_tot
        d_means[c] = float(np.sum(W * delays[c]) / n_tot)
        fano_n = float(np.var(n_glob * YEARS, ddof=1) / np.mean(n_glob * YEARS))
        fano_n_vals.append(fano_n)
        assert 0.85 <= fano_n <= 1.15, f"Poisson Fano out of range c={c}: {fano_n}"
        fk_ent = th["feynman_kac_fine"][str(delta)]
        pred = fk_ent["N_glob_p07"] if b_ctrl else fk_ent["N_glob_p04"]
        z = abs(n_mean - pred) / n_se
        max_arch_z = max(max_arch_z, z)
        assert z < 3.5, f"archive vs exact Feynman-Kac mismatch c={c}: z={z:.2f}"
        # Basin homogeneity chi2 (df=5)
        tot_b = W.sum(axis=0)
        exp_b = tot_b.sum() * (AREAS / AREAS.sum())
        chi2_b = float(np.sum((tot_b - exp_b) ** 2 / exp_b))
        assert chi2_b < 20.52, f"basin homogeneity failed c={c}: chi2={chi2_b:.2f}"  # p > 0.001

    for delta in (-1, 0, 1, 2):
        live = em.evaluate_delta_grid(delta, fk_check_cfg)
        ref = th["feynman_kac_fine"][str(delta)]
        rel = abs(live["Phi"] - ref["Phi"]) / ref["Phi"]
        max_fk_live_rel = max(max_fk_live_rel, rel)
        assert rel < 1e-3, f"live FK mismatch delta={delta}: rel={rel:.3e}"
        r = n_totals[delta + 1 + 4] / n_totals[delta + 1]
        se_r = r * math.sqrt(1.0 / n_totals[delta + 1 + 4] + 1.0 / n_totals[delta + 1])
        zr = abs(r - 1.75) / se_r
        max_ratio_z = max(max_ratio_z, zr)
        assert zr < 3.5, f"supply ratio 1.75 mismatch delta={delta}: z={zr:.2f}"

    # 5. Theorem 3 dead-time & packing checks
    pb = th["packing_bounds"]
    for key, ent in pb["serial_deadtime"].items():
        lam = ent["lambda_yr"]
        tau_yr = ent["tau_d"] / 365.0
        exp_eff = lam / (1.0 + lam * tau_yr)
        exp_fano = 1.0 / (1.0 + lam * tau_yr) ** 2
        assert abs(ent["lambda_eff_yr"] - exp_eff) < 1e-10
        assert abs(ent["fano_asymptotic"] - exp_fano) < 1e-10
        assert ent["fano_asymptotic"] < 1.0

    # 6. Theorem 4 exact detection-power check
    dp = th["detection_power"]
    lam0, T = 90.0, 41
    t = np.arange(T, dtype=np.float64)
    sxx = float(np.sum((t - t.mean()) ** 2))
    mu_bar = lam0 * (1.0 - 0.04)
    beta = lam0 * (-0.08) / (T - 1)
    z_eff = abs(beta) / math.sqrt(mu_bar / sxx)
    zc = 1.959963984540054
    p_exact = float(1.0 - em.norm_cdf(np.array([zc - z_eff]))[0] + em.norm_cdf(np.array([-zc - z_eff]))[0])
    assert abs(dp["analytic_rho_m008_two_sided"]["power"] - p_exact) < 1e-12
    assert abs(dp["analytic_rho_m008_two_sided"]["z_eff"] - z_eff) < 1e-12

    # 7. Emanuel (2022) threshold-attribution telescoping identity
    et = json.loads((data_dir / "emanuel_thresholds.json").read_text())
    dln_tc = et["dln_tc_m1_to_p2"]
    for row in et["attribution_m1_to_p2"]:
        assert abs((row["frac_from_seed_freq"] + row["frac_from_P2"]) - 1.0) < 1e-12
        assert abs((row["dln_ns"] + row["dln_p2"]) - dln_tc) < 1e-12
    assert et["attribution_m1_to_p2"][-1]["frac_from_seed_freq"] > et["attribution_m1_to_p2"][0]["frac_from_seed_freq"]

    # 8. Literature audit integrity
    lit = json.loads((data_dir / "literature_audit.json").read_text())
    assert len(lit["sources"]) == 6
    dois = {s.get("doi") for s in lit["sources"] if s.get("doi")}
    for req in ("10.1029/2021ef002275", "10.1029/2024ef004839", "10.1175/JCLI-D-21-0922.1",
                "10.1038/s41558-022-01388-4", "10.1038/s41612-026-01330-x"):
        assert req in dois, f"missing DOI {req}"

    return {
        "problem": "PC-000819",
        "claim_type": "partial_result",
        "archived_rows": 16384,
        "legacy_replay_rows_live": 64,
        "legacy_replay_rows_stored": rep_sum["replayed_rows"],
        "legacy_replay_max_err": f"{max_replay_err:.1e}",
        "archive_corr_S0_c0_c1": f"{corr_arch_01:.4f}",
        "fano_N_range": f"{min(fano_n_vals):.4f}..{max(fano_n_vals):.4f}",
        "max_archive_vs_fk_z": f"{max_arch_z:.2f}",
        "max_supply_ratio_z": f"{max_ratio_z:.2f}",
        "fk_conv_max_rel": f"{th['feynman_kac_convergence']['max_rel_Phi_diff']:.3e}",
        "fk_live_max_rel": f"{max_fk_live_rel:.3e}",
        "clamped_ou_mean": f"{ou_live['mean']:.6f}",
        "clamped_ou_p_atom_1": f"{ou_live['p_atom_1']:.6f}",
        "thm2_gamma_inf": f"{det_live['gamma_inf']:.3f}",
        "thm2_d_m1_f0_p2": f"{th['extreme_season_p2']['d-1_f0_purely_subcritical']:.3e}",
        "thm4_fn1_two_sided_power": f"{p_exact:.4f}",
        "thm4_fn1_mc_ols_power": f"{dp['mc_ols_two_sided_p005']:.4f}",
        "lit_sources": len(lit["sources"]),
    }


def run_tamper_suite(root: Path) -> int:
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        clean_bin = tdp / "clean_solve_fixed"
        compile_solver(root / "src" / "solve_fixed.cpp", clean_bin)

        def make_copy(name: str) -> Path:
            dst = tdp / name
            shutil.copytree(root, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            return dst

        def mutate_gz_json(path: Path, fn) -> None:
            with gzip.open(path, "rt", encoding="utf-8") as fh:
                d = json.load(fh)
            fn(d)
            with gzip.open(path, "wt", encoding="utf-8") as fh:
                json.dump(d, fh)

        tests: list[tuple[str, callable]] = []

        def t01(r: Path):
            p = r / "archive" / "results_0.json.gz"
            b = bytearray(p.read_bytes())
            b[len(b) // 2] ^= 0xFF
            p.write_bytes(bytes(b))
        tests.append(("archive_gz_corrupt_byte", t01))

        def t02(r: Path):
            p = r / "archive" / "solve.cpp"
            p.write_text(p.read_text() + "// tamper\n")
        tests.append(("archive_solve_cpp_tamper", t02))

        def t03(r: Path):
            p = r / "data" / "archive_manifest.json"
            d = json.loads(p.read_text())
            d["total_rows"] = 16383
            p.write_text(json.dumps(d))
        tests.append(("archive_manifest_rowcount", t03))

        def t04(r: Path):
            p = r / "archive" / "results_0.json.gz"
            mutate_gz_json(p, lambda d: d["cases"][0]["annualStorms"].__setitem__(0, 999.0))
            am = json.loads((r / "data" / "archive_manifest.json").read_text())
            am["files"]["results_0.json.gz"]["gz_bytes"] = p.stat().st_size
            am["files"]["results_0.json.gz"]["gz_sha256"] = sha256_file(p)
            am["files"]["results_0.json.gz"]["uncompressed_sha256"] = sha256_gz_raw(p)
            (r / "data" / "archive_manifest.json").write_text(json.dumps(am))
        tests.append(("storm_gt_seed_bound", t04))

        def t05(r: Path):
            p = r / "archive" / "results_1.json.gz"
            mutate_gz_json(p, lambda d: d["cases"][0]["delayDays"].__setitem__(0, 13.0))
            am = json.loads((r / "data" / "archive_manifest.json").read_text())
            am["files"]["results_1.json.gz"]["gz_bytes"] = p.stat().st_size
            am["files"]["results_1.json.gz"]["gz_sha256"] = sha256_file(p)
            am["files"]["results_1.json.gz"]["uncompressed_sha256"] = sha256_gz_raw(p)
            (r / "data" / "archive_manifest.json").write_text(json.dumps(am))
        tests.append(("delay_days_oob", t05))

        def t06(r: Path):
            p = r / "archive" / "results_3.json.gz"
            mutate_gz_json(p, lambda d: d["cases"].pop())
            am = json.loads((r / "data" / "archive_manifest.json").read_text())
            am["files"]["results_3.json.gz"]["gz_bytes"] = p.stat().st_size
            am["files"]["results_3.json.gz"]["gz_sha256"] = sha256_file(p)
            am["files"]["results_3.json.gz"]["uncompressed_sha256"] = sha256_gz_raw(p)
            (r / "data" / "archive_manifest.json").write_text(json.dumps(am))
        tests.append(("missing_archived_row", t06))

        def t07(r: Path):
            p = r / "src" / "solve_fixed.cpp"
            txt = p.read_text()
            assert "1000003ULL" in txt
            p.write_text(txt.replace("1000003ULL", "1000005ULL", 1))
        tests.append(("solver_legacy_seed_tamper", t07))

        def t08(r: Path):
            p = r / "src" / "solve_fixed.cpp"
            txt = p.read_text()
            assert "0.08 * (0.85 - moist)" in txt
            p.write_text(txt.replace("0.08 * (0.85 - moist)", "0.09 * (0.85 - moist)", 1))
        tests.append(("solver_moisture_coeff_tamper", t08))

        def t09(r: Path):
            p = r / "data" / "theory_results.json"
            d = json.loads(p.read_text())
            d["feynman_kac_fine"]["0"]["Phi"] *= 1.05
            p.write_text(json.dumps(d))
        tests.append(("fk_phi_tamper", t09))

        def t10(r: Path):
            p = r / "data" / "theory_results.json"
            d = json.loads(p.read_text())
            d["clamped_ou_stationary"]["mean"] = 0.85
            p.write_text(json.dumps(d))
        tests.append(("clamped_ou_mean_tamper", t10))

        def t11(r: Path):
            p = r / "data" / "theory_results.json"
            d = json.loads(p.read_text())
            d["deterministic_thresholds"]["gamma_inf"] = 0.08
            p.write_text(json.dumps(d))
        tests.append(("gamma_inf_tamper", t11))

        def t12(r: Path):
            p = r / "data" / "theory_results.json"
            d = json.loads(p.read_text())
            k0 = next(iter(d["packing_bounds"]["serial_deadtime"]))
            d["packing_bounds"]["serial_deadtime"][k0]["fano_asymptotic"] = 1.0
            p.write_text(json.dumps(d))
        tests.append(("deadtime_fano_tamper", t12))

        def t13(r: Path):
            p = r / "data" / "theory_results.json"
            d = json.loads(p.read_text())
            d["detection_power"]["analytic_rho_m008_two_sided"]["power"] = 0.09
            p.write_text(json.dumps(d))
        tests.append(("thm4_power_tamper", t13))

        def t14(r: Path):
            p = r / "data" / "emanuel_thresholds.json"
            d = json.loads(p.read_text())
            d["attribution_m1_to_p2"][0]["frac_from_seed_freq"] += 0.1
            p.write_text(json.dumps(d))
        tests.append(("threshold_telescope_tamper", t14))

        rejected = 0
        for idx, (label, mut) in enumerate(tests, 1):
            r = make_copy(f"t{idx:02d}")
            mut(r)
            use_bin = None if label.startswith("solver_") else clean_bin
            try:
                run_all_checks(r, prebuilt_bin=use_bin)
            except Exception as exc:
                rejected += 1
                print(f"[TAMPER {idx:02d}/{len(tests):02d} REJECTED] {label}: {type(exc).__name__}: {exc}")
            else:
                raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {label}")
        print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")
        return rejected


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--tamper", action="store_true")
    args = ap.parse_args()
    root = Path(args.root).resolve()

    summary = run_all_checks(root)
    if args.tamper:
        rej = run_tamper_suite(root)
        summary["tamper_tests_rejected"] = f"{rej}/14"
    print("CHECK_STATUS=PASS")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
