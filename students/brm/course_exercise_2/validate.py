#!/usr/bin/env python3
"""

this program checks that the serial Barnes-Hut program with theta=0 computes the
same gravitational accelerations and particle trajectories as the direct-sum
"""

import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
EX1_DIR = BASE_DIR.parent / "course_exercise_1"
LECTURE_EX1_DIR = BASE_DIR.parents[2] / "lectures" / "exercise_1"

EX2_BIN = BASE_DIR / "ex2"
EX2_MPI_BIN = BASE_DIR / "ex2_mpi"
EX2_OMP_BIN = BASE_DIR / "ex2_omp"
EX1_BIN = EX1_DIR / "ex1"
INPUT_3BODY = LECTURE_EX1_DIR / "input.dat"
RANDOM_SPHERE_SRC = LECTURE_EX1_DIR / "random_sphere.f90"

# Tolerance accounts for the 7-decimal es15.7 output formatting in output.dat
TOL = 1.0e-6


def ensure_built():
    """Compile ex2, ex2_mpi, ex2_omp, and ex1 if their executables are not present."""
    if not EX2_BIN.exists() or not EX2_MPI_BIN.exists() or not EX2_OMP_BIN.exists():
        print("Building ex2, ex2_mpi and ex2_omp...")
        subprocess.run(["make", "-C", str(BASE_DIR), "all"], check=True)
    if not EX1_BIN.exists():
        print("Building Exercise 1 (ex1)...")
        subprocess.run(["make", "-C", str(EX1_DIR), "ex1"], check=True)


def parse_output(path):
    """Read an output.dat file into a list of float rows."""
    rows = []
    with open(path, "r") as f:
        for line in f:
            stripped = line.strip()
            if stripped:
                rows.append([float(x) for x in stripped.split()])
    return rows


def max_row_diff(rows_a, rows_b):
    """Return the maximum absolute difference across two parsed output tables."""
    if len(rows_a) != len(rows_b):
        raise ValueError(f"Snapshot count mismatch: {len(rows_a)} vs {len(rows_b)}")
    max_diff = 0.0
    for ra, rb in zip(rows_a, rows_b):
        if len(ra) != len(rb):
            raise ValueError(f"Column count mismatch: {len(ra)} vs {len(rb)}")
        for a, b in zip(ra, rb):
            diff = abs(a - b)
            if diff > max_diff:
                max_diff = diff
    return max_diff


def run_and_compare_ex1(input_file, tmpdir, label):
    """Run ex1 and ex2 (theta=0, eps=1e-3) in isolated temp subdirs and compare."""
    dir1 = tmpdir / f"{label}_ex1"
    dir2 = tmpdir / f"{label}_ex2"
    dir1.mkdir()
    dir2.mkdir()

    subprocess.run([str(EX1_BIN), str(input_file)], cwd=dir1, check=True)
    subprocess.run(
        [str(EX2_BIN), str(input_file), "0.0", "0.001"], cwd=dir2, check=True
    )

    rows_ex1 = parse_output(dir1 / "output.dat")
    rows_ex2 = parse_output(dir2 / "output.dat")
    diff = max_row_diff(rows_ex1, rows_ex2)
    return len(rows_ex1), diff


def direct_leapfrog_unsoftened(input_file):
    """64-bit direct-sum leapfrog with eps = 0 to check ex2 with theta = 0, eps = 0."""
    with open(input_file, "r") as f:
        dt = float(f.readline().strip())
        dt_out = float(f.readline().strip())
        t_end = float(f.readline().strip())
        n = int(f.readline().strip())
        m, x, y, z, vx, vy, vz = [], [], [], [], [], [], []
        for _ in range(n):
            vals = [float(v) for v in f.readline().split()]
            m.append(vals[0])
            x.append(vals[1])
            y.append(vals[2])
            z.append(vals[3])
            vx.append(vals[4])
            vy.append(vals[5])
            vz.append(vals[6])

    def accelerations():
        ax = [0.0] * n
        ay = [0.0] * n
        az = [0.0] * n
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                dx = x[j] - x[i]
                dy = y[j] - y[i]
                dz = z[j] - z[i]
                r2 = dx * dx + dy * dy + dz * dz
                r3 = r2 * math.sqrt(r2)
                fac = m[j] / r3
                ax[i] += dx * fac
                ay[i] += dy * fac
                az[i] += dz * fac
        return ax, ay, az

    n_steps = round(t_end / dt)
    out_every = max(1, round(dt_out / dt))
    half_dt = 0.5 * dt

    ax, ay, az = accelerations()
    rows = []
    for step in range(1, n_steps + 1):
        for i in range(n):
            vx[i] += ax[i] * half_dt
            vy[i] += ay[i] * half_dt
            vz[i] += az[i] * half_dt
            x[i] += vx[i] * dt
            y[i] += vy[i] * dt
            z[i] += vz[i] * dt

        ax, ay, az = accelerations()

        for i in range(n):
            vx[i] += ax[i] * half_dt
            vy[i] += ay[i] * half_dt
            vz[i] += az[i] * half_dt

        if step % out_every == 0:
            row = [step * dt]
            for i in range(n):
                row.extend([x[i], y[i], z[i]])
            rows.append(row)

    return rows


def main():
    ensure_built()
    all_passed = True

    with tempfile.TemporaryDirectory() as tmp:
        tmpdir = Path(tmp)

        # Build a short 3-body input (t_end = 1.0, 1000 steps) from lectures/exercise_1/input.dat
        short_3body = tmpdir / "short_3body.dat"
        lines = INPUT_3BODY.read_text().splitlines()
        lines[2] = "1.0"
        short_3body.write_text("\n".join(lines) + "\n")

        # 1. Test 1: 3-body orbit, ex2 (theta=0, eps=1e-3) vs. Exercise 1 (eps2=1e-6)
        n_snap, diff1 = run_and_compare_ex1(short_3body, tmpdir, "test1_3body")
        ok1 = diff1 < TOL
        all_passed = all_passed and ok1
        print(
            f"[{'PASS' if ok1 else 'FAIL'}] Test 1 — 3-body short run vs ex1 "
            f"(theta=0, eps=1e-3, {n_snap} snapshots): max abs diff = {diff1:.3e}"
        )

        # 2. Test 2: 100-particle sphere, ex2 (theta=0, eps=1e-3) vs. Exercise 1
        rand_bin = tmpdir / "random_sphere"
        subprocess.run(
            ["gfortran", "-O2", "-o", str(rand_bin), str(RANDOM_SPHERE_SRC)],
            check=True,
        )
        sphere_100 = tmpdir / "sphere_100.dat"
        with open(sphere_100, "w") as f:
            subprocess.run([str(rand_bin), "100", "1126"], stdout=f, check=True)

        n_snap, diff2 = run_and_compare_ex1(sphere_100, tmpdir, "test2_sphere100")
        ok2 = diff2 < TOL
        all_passed = all_passed and ok2
        print(
            f"[{'PASS' if ok2 else 'FAIL'}] Test 2 — 100-particle sphere vs ex1 "
            f"(theta=0, eps=1e-3, {n_snap} snapshots): max abs diff = {diff2:.3e}"
        )

        # 3. Test 3: Exact unsoftened theta=0, eps=0 check on short 3-body orbit
        dir3 = tmpdir / "test3_unsoftened"
        dir3.mkdir()
        subprocess.run(
            [str(EX2_BIN), str(short_3body), "0.0", "0.0"], cwd=dir3, check=True
        )
        rows_ex2_zero = parse_output(dir3 / "output.dat")
        rows_ref_zero = direct_leapfrog_unsoftened(short_3body)
        diff3 = max_row_diff(rows_ex2_zero, rows_ref_zero)
        ok3 = diff3 < TOL
        all_passed = all_passed and ok3
        print(
            f"[{'PASS' if ok3 else 'FAIL'}] Test 3 — 3-body unsoftened direct sum "
            f"(theta=0, eps=0, {len(rows_ex2_zero)} snapshots): max abs diff = {diff3:.3e}"
        )

        # 4. compare MPI version (ex2_mpi) against serial ex2 for 1, 2, 3 and 4 ranks
        # np=3 does not divide 100 so this also checks uneven block sizes
        dir_ser = tmpdir / "test4_serial"
        dir_ser.mkdir()
        subprocess.run([str(EX2_BIN), str(sphere_100)], cwd=dir_ser, check=True)
        rows_serial = parse_output(dir_ser / "output.dat")

        for np_ranks in (1, 2, 3, 4):
            dir_mpi = tmpdir / f"test4_mpi_np{np_ranks}"
            dir_mpi.mkdir()
            subprocess.run(
                ["mpirun", "-np", str(np_ranks), str(EX2_MPI_BIN), str(sphere_100)],
                cwd=dir_mpi,
                check=True,
            )
            rows_mpi = parse_output(dir_mpi / "output.dat")
            diff_mpi = max_row_diff(rows_serial, rows_mpi)
            ok_mpi = diff_mpi < TOL
            all_passed = all_passed and ok_mpi
            print(
                f"[{'PASS' if ok_mpi else 'FAIL'}] Test 4 (np={np_ranks}): 100-particle sphere "
                f"ex2_mpi vs ex2 ({len(rows_mpi)} snapshots), max abs diff = {diff_mpi:.3e}"
            )

        # 5. check edge case where we have more ranks than particles (3 bodies, 4 ranks)
        dir_ser3 = tmpdir / "test5_serial"
        dir_mpi3 = tmpdir / "test5_mpi_np4"
        dir_ser3.mkdir()
        dir_mpi3.mkdir()
        subprocess.run([str(EX2_BIN), str(short_3body)], cwd=dir_ser3, check=True)
        subprocess.run(
            ["mpirun", "-np", "4", str(EX2_MPI_BIN), str(short_3body)],
            cwd=dir_mpi3,
            check=True,
        )
        diff5 = max_row_diff(
            parse_output(dir_ser3 / "output.dat"), parse_output(dir_mpi3 / "output.dat")
        )
        ok5 = diff5 < TOL
        all_passed = all_passed and ok5
        print(
            f"[{'PASS' if ok5 else 'FAIL'}] Test 5 (np=4, N=3): more ranks than particles "
            f"ex2_mpi vs ex2, max abs diff = {diff5:.3e}"
        )

        # 6. check openmp version with both static and dynamic schedules against serial ex2
        for sched in ("static", "dynamic"):
            dir_omp = tmpdir / f"test6_omp_{sched}"
            dir_omp.mkdir()
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = "4"
            env["OMP_SCHEDULE"] = sched
            subprocess.run(
                [str(EX2_OMP_BIN), str(sphere_100)],
                cwd=dir_omp,
                env=env,
                check=True,
            )
            rows_omp = parse_output(dir_omp / "output.dat")
            diff_omp = max_row_diff(rows_serial, rows_omp)
            ok_omp = diff_omp < TOL
            all_passed = all_passed and ok_omp
            print(
                f"[{'PASS' if ok_omp else 'FAIL'}] Test 6 (omp {sched}, 4 threads): 100-particle sphere "
                f"ex2_omp vs ex2, max abs diff = {diff_omp:.3e}"
            )

    if not all_passed:
        print("\nValidation FAILED.")
        sys.exit(1)

    print("\nAll validation checks PASSED.")


if __name__ == "__main__":
    main()
