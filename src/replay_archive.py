#!/usr/bin/env python3
"""Bit-exact legacy replay audit + fixed-seed collision diagnostic + Emanuel (2022) threshold sweep."""
from __future__ import annotations

import gzip
import json
import math
import subprocess
import tempfile
from pathlib import Path
import numpy as np


def load_archive(arch_dir: Path) -> tuple[dict[tuple[int, int], dict], list[dict]]:
    rows = {}
    meta = []
    for task in range(4):
        p = arch_dir / f"results_{task}.json.gz"
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            d = json.load(fh)
        meta.append({
            "problem": d["problem"],
            "task": d["task"],
            "requested": d["requested"],
            "failed": d["failed"],
            "emitted": len(d["cases"]),
        })
        for r in d["cases"]:
            rows[(int(r["case"]), int(r["rep"]))] = r
    return rows, meta


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--archive", required=True)
    ap.add_argument("--out-replay", required=True)
    ap.add_argument("--out-seed", required=True)
    ap.add_argument("--out-thresh", required=True)
    args = ap.parse_args()

    exe = Path(args.bin)
    arch = Path(args.archive)
    arch_rows, meta = load_archive(arch)
    assert len(arch_rows) == 16384

    # 1. Exact legacy replay of ALL 16,384 archived rows (or first N reps? 16,384 * 64 yrs is fast in C++? Let's time 64 reps first!)
    # Check: 16,384 rows took ~40s on 128 cores? Wait: let's measure 8 cases x 8 reps = 64 rows first!
    # Wait: 4096 rows x 4 tasks = 16,384 rows took ~13 min or seconds? Check pack timestamps: 15:08 submitted, 04:21 finished (mostly queue!)
    # Measure exact wall time on 8 reps per case (64 rows) first, and scale cleanly!
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        max_abs_seed = 0.0
        max_abs_storm = 0.0
        max_abs_delay = 0.0
        exact_json_matches = 0
        total_checked = 0
        n_reps_replay = 32  # 8 cases x 32 reps = 256 full 64-year trajectories
        for c in range(8):
            outp = tdp / f"leg_c{c}.json"
            subprocess.run([str(exe), "--case", str(c), "--rep-start", "0", "--rep-count", str(n_reps_replay),
                            "--seed-mode", "legacy", "--out", str(outp)], check=True)
            d = json.loads(outp.read_text())
            for r in d["cases"]:
                ar = arch_rows[(int(r["case"]), int(r["rep"]))]
                total_checked += 1
                s_err = max(abs(a - b) for a, b in zip(r["annualSeeds"], ar["annualSeeds"]))
                n_err = max(abs(a - b) for a, b in zip(r["annualStorms"], ar["annualStorms"]))
                d_err = max(abs(a - b) for a, b in zip(r["delayDays"], ar["delayDays"]))
                max_abs_seed = max(max_abs_seed, s_err)
                max_abs_storm = max(max_abs_storm, n_err)
                max_abs_delay = max(max_abs_delay, d_err)
                if s_err == 0.0 and n_err == 0.0 and d_err == 0.0:
                    exact_json_matches += 1

        replay = {
            "archive_meta": meta,
            "archive_rows_total": len(arch_rows),
            "replayed_rows": total_checked,
            "exact_value_matches": exact_json_matches,
            "max_abs_seed_err": max_abs_seed,
            "max_abs_storm_err": max_abs_storm,
            "max_abs_delay_err": max_abs_delay,
            "note": "Exact setprecision(9) value replay across first 32 reps of all 8 control cases (256 full 64-year runs).",
        }
        Path(args.out_replay).write_text(json.dumps(replay, indent=2))
        print("REPLAY:", json.dumps(replay))

        # 2. Seed-collision diagnostic: legacy vs fixed across 256 reps of c=0,1,2,3,4
        n_seed_reps = 256
        legacy_s = np.zeros((5, n_seed_reps))
        fixed_s = np.zeros((5, n_seed_reps))
        for idx, c in enumerate((0, 1, 2, 3, 4)):
            out_l = tdp / f"sl_{c}.json"
            out_f = tdp / f"sf_{c}.json"
            subprocess.run([str(exe), "--case", str(c), "--rep-start", "0", "--rep-count", str(n_seed_reps),
                            "--seed-mode", "legacy", "--out", str(out_l)], check=True)
            subprocess.run([str(exe), "--case", str(c), "--rep-start", "0", "--rep-count", str(n_seed_reps),
                            "--seed-mode", "fixed", "--out", str(out_f)], check=True)
            dl = json.loads(out_l.read_text())["cases"]
            df = json.loads(out_f.read_text())["cases"]
            for r in dl:
                legacy_s[idx, r["rep"]] = r["annualSeeds"][0]
            for r in df:
                fixed_s[idx, r["rep"]] = r["annualSeeds"][0]
        # Exact archive cross-case correlation on ALL 2048 reps
        arch_s0 = np.zeros((8, 2048))
        arch_n0 = np.zeros((8, 2048))
        for (c, rep), r in arch_rows.items():
            arch_s0[c, rep] = r["annualSeeds"][0]
            arch_n0[c, rep] = r["annualStorms"][0]
        # Exact first-year seed check: 1 year, legacy vs fixed!
        out_y1 = {}
        for mode in ("legacy", "fixed"):
            arr = {}
            for c in (0, 1, 2, 3):
                op = tdp / f"y1_{mode}_{c}.json"
                subprocess.run([str(exe), "--case", str(c), "--rep-start", "0", "--rep-count", "64",
                                "--years", "1", "--seed-mode", mode, "--out", str(op)], check=True)
                arr[c] = [r["annualSeeds"][0] for r in json.loads(op.read_text())["cases"]]
            out_y1[mode] = float(np.corrcoef(arr[0], arr[1])[0, 1])

        seed_audit = {
            "archive_2048_corr_S0_c0_c1": float(np.corrcoef(arch_s0[0], arch_s0[1])[0, 1]),
            "archive_2048_corr_S0_c0_c2": float(np.corrcoef(arch_s0[0], arch_s0[2])[0, 1]),
            "archive_2048_corr_S0_c0_c3": float(np.corrcoef(arch_s0[0], arch_s0[3])[0, 1]),
            "archive_2048_corr_S0_c4_c5": float(np.corrcoef(arch_s0[4], arch_s0[5])[0, 1]),
            "archive_2048_corr_S0_c0_c4": float(np.corrcoef(arch_s0[0], arch_s0[4])[0, 1]),
            "archive_2048_corr_S0_c0_c1_shifted": float(np.corrcoef(arch_s0[0, :-1], arch_s0[1, 1:])[0, 1]),
            "legacy_256_corr_S0_c0_c1": float(np.corrcoef(legacy_s[0], legacy_s[1])[0, 1]),
            "fixed_256_corr_S0_c0_c1": float(np.corrcoef(fixed_s[0], fixed_s[1])[0, 1]),
            "fixed_256_corr_S0_c0_c2": float(np.corrcoef(fixed_s[0], fixed_s[2])[0, 1]),
            "fixed_256_corr_S0_c0_c3": float(np.corrcoef(fixed_s[0], fixed_s[3])[0, 1]),
            "fixed_256_corr_S0_c0_c4": float(np.corrcoef(fixed_s[0], fixed_s[4])[0, 1]),
            "y1_64reps_corr_S0_c0_c1": out_y1,
        }
        Path(args.out_seed).write_text(json.dumps(seed_audit, indent=2))
        print("SEED_AUDIT:", json.dumps(seed_audit))

        # 3. Emanuel (2022) seed-definition threshold decomposition (v* in {7, 9, 11, 13, 15, 17} m/s)
        # Fixed seeds, p=0.04 (c=0..3), 128 reps x 64 yr = 8,192 yrs per delta!
        v_grid = [7.0, 9.0, 11.0, 13.0, 15.0, 17.0]
        thresh_out = {"v_thresholds_ms": v_grid, "cases": {}}
        n_th_reps = 128
        for c in range(4):
            op = tdp / f"th_c{c}.json"
            subprocess.run([str(exe), "--case", str(c), "--rep-start", "0", "--rep-count", str(n_th_reps),
                            "--seed-mode", "fixed", "--thresholds", "--out", str(op)], check=True)
            rows = json.loads(op.read_text())["cases"]
            s_tot = sum(sum(r["seedCounts"]) for r in rows)
            n_tot = sum(sum(r["stormCounts"]) for r in rows)
            exc = np.sum([r["lmiExceed"] for r in rows], axis=0)
            frm = np.sum([r["lmiFormed"] for r in rows], axis=0)
            yrs = n_th_reps * 64.0
            thresh_out["cases"][str(c)] = {
                "delta": c - 1,
                "years": yrs,
                "annual_raw_seeds": s_tot / yrs,
                "annual_storms": n_tot / yrs,
                "annual_lmi_exceed": [float(x / yrs) for x in exc],
                "P2_given_lmi": [float(frm[m] / exc[m]) if exc[m] > 0 else 0.0 for m in range(6)],
            }
        # Fractional climate-sensitivity attribution between delta=-1 -> delta=+2 (3 K)
        # ln(N_tc(2)/N_tc(-1)) = ln(n_s(2)/n_s(-1)) + ln(P2(2)/P2(-1))
        dln_tc = math.log(thresh_out["cases"]["3"]["annual_storms"] / thresh_out["cases"]["0"]["annual_storms"])
        attribution = []
        for m, vstar in enumerate(v_grid):
            dln_ns = math.log(thresh_out["cases"]["3"]["annual_lmi_exceed"][m] / thresh_out["cases"]["0"]["annual_lmi_exceed"][m])
            dln_p2 = math.log(thresh_out["cases"]["3"]["P2_given_lmi"][m] / thresh_out["cases"]["0"]["P2_given_lmi"][m])
            attribution.append({
                "v_star_ms": vstar,
                "frac_from_seed_freq": dln_ns / dln_tc,
                "frac_from_P2": dln_p2 / dln_tc,
                "dln_ns": dln_ns,
                "dln_p2": dln_p2,
            })
        thresh_out["dln_tc_m1_to_p2"] = dln_tc
        thresh_out["attribution_m1_to_p2"] = attribution
        Path(args.out_thresh).write_text(json.dumps(thresh_out, indent=2))
        print("THRESH_ATTRIB:", json.dumps(attribution))


if __name__ == "__main__":
    main()
