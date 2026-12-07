#!/usr/bin/env python3
"""
CTest for background_flows = 'pfirsch_schlueter' of the thermal-force applet
(i_option = 16, tokamak driver with flux profiles). The flows themselves are
checked by test_homma_ps_background; this test checks the parts that need
GORILLA, on EXAMPLES/thermal_force_tokamak (GORILLA's analytic circular
tokamak, R0 = 170 cm, a = 50 cm, B0 = 2 T, q = 1.1 + 2 (r/a)^2) with a coarse
mesh (20 x 40 x 20) and two ions at t = 0 only:

  <B^2>       thermal_force_b2_average.dat (field lines in GORILLA's field-line
              mode) against the exact average of the analytic field,
              B0^2 (R0^2 + r^2/q^2)/(R0 sqrt(R0^2 - r^2)); the error must be
              below 2 % of the Pfirsch-Schlueter amplitude 2 r/R0 (0.26 % at
              the example mesh 40 x 80 x 40)
  eps_Phi     an electrostatic potential stops the run (Homma 2016 assumption 6)
  Er.dat      a nonzero E_r profile stops the run
  start surface  background_profile = 'flux_frozen' with start_distribution =
              'poloidal_circle' (400 ions at t = 0): mean minor radius r = 25 cm
              of the start circle (guiding centres within Larmor radii), mean
              R - R_s = -25 cm and Z = 0 (uniform poloidal angle); and
              'flux_frozen' with collision_background_at = 'gyro_orbit' is refused
"""
import csv
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

try:
    import f90nml
except ImportError:
    sys.exit("f90nml is required to run this test (pip install f90nml)")

EXAMPLE_FILES = ("gorilla_applets.inp", "gorilla.inp", "tetra_grid.inp", "field_divB0.inp", "preload_for_SYNCH.inp")
R0, A, B0, Q0, Q1 = 170.0, 50.0, 2.0e4, 1.1, 2.0


def prepare(root, work, name, overrides=None):
    case_dir = work / name
    if case_dir.exists():
        shutil.rmtree(case_dir)
    example = root / "EXAMPLES" / "thermal_force_tokamak"
    case_dir.mkdir(parents=True)
    for f in EXAMPLE_FILES:
        shutil.copy(example / f, case_dir / f)
    shutil.copytree(example / "profiles", case_dir / "profiles")
    nml = f90nml.read(example / "thermal_force.inp")
    nml["thermal_force_nml"].update({"background_flows": "pfirsch_schlueter", "n_particles": 2,
                                     "output_times": [0.0], "output_file": "out.csv"})
    nml["thermal_force_nml"].update(overrides or {})
    nml.write(case_dir / "thermal_force.inp")
    grid = f90nml.read(case_dir / "tetra_grid.inp")
    grid["tetra_grid_nml"].update({"n1": 20, "n2": 40, "n3": 20})
    grid.write(case_dir / "tetra_grid.inp", force=True)
    return case_dir


def run(binary, case_dir):
    return subprocess.run([str(binary)], cwd=case_dir, capture_output=True, text=True)


def main():
    root = Path(os.environ["APPLETS_ROOT"])
    binary = Path(os.environ["GORILLA_APPLETS_BIN"])
    work = Path(os.environ["WORK_DIR"])
    failures = []

    case_dir = prepare(root, work, "b2_average")
    result = run(binary, case_dir)
    if result.returncode != 0:
        print(result.stdout[-3000:], result.stderr[-3000:])
        sys.exit("FAIL: run with background_flows = 'pfirsch_schlueter'")
    worst, n_surf = 0.0, 0
    with open(case_dir / "thermal_force_b2_average.dat") as f:
        for line in f:
            if line.startswith("#"):
                continue
            s, r_start, b2 = map(float, line.split())
            r = r_start - R0
            q = Q0 + Q1 * (r / A) ** 2
            exact = B0**2 * (R0**2 + r**2 / q**2) / (R0 * math.sqrt(R0**2 - r**2))
            worst = max(worst, abs(b2 / exact - 1.0) / (2.0 * r / R0))
            n_surf += 1
    ok = worst < 0.02 and n_surf >= 60
    print(f"{'ok  ' if ok else 'FAIL'} <B^2> on {n_surf} surfaces: max |<B^2>/exact - 1|/(2 r/R0) = {worst:.2e}")
    if not ok:
        failures.append("<B^2>")
    header = (case_dir / "out.csv").read_text()
    ok = "background_flows: pfirsch_schlueter" in header
    print(f"{'ok  ' if ok else 'FAIL'} output header records background_flows")
    if not ok:
        failures.append("header")

    case_dir = prepare(root, work, "eps_phi")
    gorilla = (case_dir / "gorilla.inp").read_text().splitlines()
    gorilla = [" eps_Phi = 1.d-3 ," if line.strip().startswith("eps_Phi") else line for line in gorilla]
    (case_dir / "gorilla.inp").write_text("\n".join(gorilla) + "\n")
    result = run(binary, case_dir)
    ok = result.returncode != 0 and "assumes no electric field" in result.stdout + result.stderr
    print(f"{'ok  ' if ok else 'FAIL'} eps_Phi /= 0 stops the run")
    if not ok:
        failures.append("eps_Phi")

    case_dir = prepare(root, work, "er_profile")
    er = case_dir / "profiles" / "Er.dat"
    lines = er.read_text().splitlines()
    er.write_text("\n".join(line if line.startswith("#") else f"{line.split()[0]} 1.0e-3" for line in lines) + "\n")
    result = run(binary, case_dir)
    ok = result.returncode != 0 and "Er.dat is not zero" in result.stdout + result.stderr
    print(f"{'ok  ' if ok else 'FAIL'} Er.dat /= 0 stops the run")
    if not ok:
        failures.append("Er.dat")

    case_dir = prepare(root, work, "frozen_circle", {"background_profile": "flux_frozen", "n_particles": 400,
                                                     "start_distribution": "poloidal_circle",
                                                     "collision_background_at": "guiding_centre"})
    result = run(binary, case_dir)
    if result.returncode != 0:
        print(result.stdout[-3000:], result.stderr[-3000:])
        sys.exit("FAIL: run with flux_frozen and poloidal_circle")
    with open(case_dir / "out.csv") as f:
        row = next(r for r in csv.DictReader(line for line in f if not line.startswith("#"))
                   if r["run"].strip() == "gradient")
    r_mean, x_mean, z_mean = float(row["mean_r"]), float(row["mean_x"]), float(row["mean_z"])
    x_se, z_se = float(row["se_x"]), float(row["se_z"])
    ok = abs(r_mean - 25.0) < 0.05 and abs(x_mean + 25.0) < 4 * x_se + 0.05 and abs(z_mean) < 4 * z_se + 0.05
    print(f"{'ok  ' if ok else 'FAIL'} poloidal circle: mean r = {r_mean:.4f} cm, mean R - R_s = {x_mean:.2f} "
          f"+- {x_se:.2f} cm, mean Z = {z_mean:.2f} +- {z_se:.2f} cm")
    if not ok:
        failures.append("poloidal circle")

    case_dir = prepare(root, work, "frozen_gyro_orbit", {"background_profile": "flux_frozen",
                                                         "collision_background_at": "gyro_orbit"})
    result = run(binary, case_dir)
    ok = result.returncode != 0 and "flux_frozen" in result.stdout + result.stderr
    print(f"{'ok  ' if ok else 'FAIL'} flux_frozen with gyro_orbit is refused")
    if not ok:
        failures.append("flux_frozen input check")

    if failures:
        sys.exit("FAIL: " + ", ".join(failures))
    print("PASS: Pfirsch-Schlueter background, flux_frozen, poloidal_circle")


if __name__ == "__main__":
    main()
