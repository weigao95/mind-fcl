"""Demo of the replication: Tables I-III, EPA figure and ablation of
"Efficient Incremental Penetration Depth Estimation between Convex
Geometries" (IROS 2024), and a check against exact depths.

Environment: N (runs per cell, 10000), REPS (timing repetitions, 7),
SEED (1), CASES (poses per pair of the exact check, 400), OUT_DIR.
"""
import os
import subprocess
import sys
import tempfile

import numpy as np

import exact_depth

BIN = os.environ.get("BENCH_DIR", "/opt/bench")
PAIRS = ["sphere-sphere", "capsule-capsule", "sphere-capsule"]
ANGLES = ["ours5", "ours25", "ours45"]
PAPER_ERR = {"sphere-sphere": [0.909, 1.018, 1.03, 1.58],
             "capsule-capsule": [1.092, 1.12, 1.12, 0.39],
             "sphere-capsule": [1.255, 1.31, 1.30, 1.72]}
PAPER_DIR = {"sphere-sphere": [1.82, 1.38, 1.93, 8.84],
             "capsule-capsule": [3.19, 3.42, 3.23, 10.39],
             "sphere-capsule": [2.25, 2.31, 2.30, 10.72]}
PAPER_US = {"sphere-sphere": [1.9, 2.1, 2.3, 85.1],
            "capsule-capsule": [1.6, 1.9, 2.0, 39.5],
            "sphere-capsule": [2.0, 2.2, 2.4, 61.5]}


def run(out_dir, log, *args):
    done = subprocess.run([str(a) for a in args], check=True, text=True,
                          stdout=subprocess.PIPE)
    with open(os.path.join(out_dir, log), "w", encoding="ascii") as f:
        f.write(done.stdout)
    return [line.split(",") for line in done.stdout.splitlines()]


def primitives(rows, checks):
    acc = {(r[1], r[2]): [float(x) for x in r[3:]] for r in rows
           if r[0] == "ACC"}
    us = {r[1]: [float(x) for x in r[2:]] for r in rows if r[0] == "TIME"}
    print("\nMean depth error in um (paper Table I in brackets)")
    for p in PAIRS:
        print(f"  {p:16s}" + "".join(
            f" {m} {acc[p, m][0]:.3f} ({ref})" for m, ref in
            zip(ANGLES + ["libccd"], PAPER_ERR[p]))
            + f" fclEPA {acc[p, 'fclEPA'][0]:.3f}"
            f" newEPA {acc[p, 'newEPA'][0]:.3f}")
    print("Median depth error in um; failures and errors > 100 um")
    for p in PAIRS:
        print(f"  {p:16s}" + "".join(
            f" {m} {acc[p, m][1]:.3f};{acc[p, m][3]:.0f},{acc[p, m][4]:.0f}"
            for m in ANGLES + ["libccd", "fclEPA", "newEPA"]))
    print("Mean direction error in mrad (paper Table II in brackets)")
    for p in PAIRS:
        print(f"  {p:16s}" + "".join(
            f" {m} {acc[p, m][2]:.2f} ({ref})" for m, ref in
            zip(ANGLES + ["libccd"], PAPER_DIR[p]))
            + f" fclEPA {acc[p, 'fclEPA'][2]:.2f}"
            f" newEPA {acc[p, 'newEPA'][2]:.2f}")
    print("Mean time in us (paper Table III in brackets); libccd is GJK+EPA")
    for p in PAIRS:
        t = us[p]
        print(f"  {p:16s}" + "".join(
            f" {m} {v:.2f} ({ref})" for m, v, ref in
            zip(ANGLES + ["libccd"], t, PAPER_US[p]))
            + f" libccd-EPA-only {t[3] - t[4]:.2f} fclEPA {t[6]:.2f}"
            f" newGJK+EPA {t[5]:.2f}")
    print("Speed ratio libccd/ours (paper in brackets)")
    good = True
    for p in PAIRS:
        line = ""
        for i, m in enumerate(ANGLES):
            ratio, ref = us[p][3] / us[p][i], PAPER_US[p][3] / PAPER_US[p][i]
            good &= ratio >= 0.5 * ref
            line += (f" {m} {ratio:.1f} ({ref:.1f});"
                     f" fclEPA {us[p][6] / us[p][i]:.1f}")
        print(f"  {p:16s}{line}")
    checks.append(("C1 depth error <= 2x paper, 9 cells", all(
        acc[p, m][0] <= 2 * PAPER_ERR[p][i] for p in PAIRS
        for i, m in enumerate(ANGLES))))
    checks.append(("C2 direction error <= 2x paper, 9 cells", all(
        acc[p, m][2] <= 2 * PAPER_DIR[p][i] for p in PAIRS
        for i, m in enumerate(ANGLES))))
    fails = sum(acc[p, m][3] for p in PAIRS for m in ANGLES)
    total = sum(acc[p, m][5] for p in PAIRS for m in ANGLES)
    checks.append(("C4 speed ratio >= half of paper, 9 cells", good))
    return fails, total


def polyhedra(rows, n, checks):
    print("\nPolyhedron-capsule, time in us and support calls (45 deg)")
    print("  vertices ours5 ours45 no-shortcut libccd | libccd/ours5 "
          "libccd/ours45 (EPA only) fclEPA/ours45 | calls with/without ratio time-ratio")
    speed, calls = [], []
    fails = 0
    for r in rows:
        if r[0] != "POLY":
            continue
        v = [float(x) for x in r[1:]]
        speed += [v[4] / v[1], v[4] / v[2]]
        calls.append((v[7] / v[6], v[3] / v[2]))
        fails += v[8]
        print(f"  {v[0]:6.0f} {v[1]:6.2f} {v[2]:6.2f} {v[3]:6.2f} {v[4]:7.2f}"
              f" | {v[4] / v[1]:5.1f} {v[4] / v[2]:5.1f} "
              f"({(v[4] - v[5]) / v[2]:.1f}) {v[12] / v[2]:.1f} | {v[6]:.1f} {v[7]:.1f} "
              f"{v[7] / v[6]:.2f} {v[3] / v[2]:.2f} | failed {v[8]:.0f} "
              f"{v[9]:.0f}, deeper than EPA {v[10]:.0f} {v[11]:.0f}")
    checks.append(("C5 polyhedra: speed ratio >= 3", min(speed) >= 3))
    checks.append(("C6 ablation: calls and time ratio >= 1.5",
                   min(min(c) for c in calls) >= 1.5))
    return fails, 2 * n * len(calls)


def exact(out_dir, seed, tols):
    shapes_path = os.path.join(out_dir, "shapes.txt")
    cases_path = os.path.join(out_dir, "cases.csv")
    original_path = os.path.join(out_dir, "fcl_original.txt")
    shapes = exact_depth.make_shapes(shapes_path, seed)
    count = os.environ.get("CASES", "400")
    subprocess.run([f"{BIN}/pd_benchmark", "cases", shapes_path, cases_path,
                    count, str(seed), *tols], check=True)
    subprocess.run([f"{BIN}/fcl_original", shapes_path, cases_path,
                    original_path], check=True)
    methods, table = exact_depth.evaluate(shapes, cases_path, original_path)
    print(f"\nAgainst the exact depth (convex hull), {count} poses per pair:")
    print("  median |error| um / largest error um / share within 10 um / fails")
    for pair, entry in table.items():
        print("  " + "-".join(pair) + ": moved by the result, remaining "
              f"overlap <= {1e6 * np.max(entry['residual']):.2f} um")
        for m in methods:
            e = np.array(entry[m])
            ok = np.abs(e[~np.isnan(e)])
            if len(ok) == 0:
                print(f"    {m:14s} all failed")
                continue
            print(f"    {m:14s} {1e6 * np.median(ok):10.3f} "
                  f"{1e6 * ok.max():12.1f} {100 * np.mean(ok <= 1e-5):6.1f} % "
                  f"{np.isnan(e).sum():4d}")


def main():
    n = int(os.environ.get("N", "10000"))
    reps = os.environ.get("REPS", "7")
    seed = int(os.environ.get("SEED", "1"))
    out_dir = os.environ.get("OUT_DIR") or tempfile.mkdtemp(prefix="mindfcl_")
    bench = f"{BIN}/pd_benchmark"
    print(f"[demo] N={n} REPS={reps} SEED={seed} OUT_DIR={out_dir}")
    checks = []
    cal = run(out_dir, "calibrate.csv", bench, "calibrate", 2000, 11)
    tols = cal[-1][1:]
    for r in cal[:-1]:
        print("  tolerance", *r[1:])
    print("tolerance chosen (libccd, fclEPA):", *tols)
    f1, t1 = primitives(run(out_dir, "primitives.csv", bench, "primitives",
                            n, reps, seed, *tols), checks)
    f2, t2 = polyhedra(run(out_dir, "polyhedra.csv", bench, "polyhedra",
                           n, reps, seed, *tols), n, checks)
    checks.append((f"C3 status OK in >= 99.9 % ({f1 + f2:.0f} failures in "
                   f"{t1 + t2:.0f})", f1 + f2 <= 0.001 * (t1 + t2)))
    exact(out_dir, seed, tols)
    print()
    for name, good in sorted(checks):
        print(f"[demo] {'pass' if good else 'FAIL'}: {name}")
    passed = all(good for _, good in checks)
    print("[demo] RESULT: " + ("PASS" if passed else "FAIL"))
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
