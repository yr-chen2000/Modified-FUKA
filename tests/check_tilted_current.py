"""Check baryon-current conservation using the public Cartesian ID exporter."""

import argparse
import csv
import math
import os
from pathlib import Path
import subprocess
import tempfile


def flux(row, axis, orbital, orbital_x):
    if row["region"] != "star":
        raise ValueError("current stencil extends outside the star")
    psi, lapse, rho = (float(row[k]) for k in ("psi", "lapse", "rho"))
    u = [float(row["U_" + i]) for i in "xyz"]
    beta = [float(row["beta_" + i]) for i in "xyz"]
    x, y = float(row["x"]), float(row["y"])
    frame = [orbital * (-y + axis[1]), orbital * (x + axis[0]) - orbital_x * float(row["z"]),
             axis[2] + orbital_x * (y - axis[1])]
    lorentz = 1.0 / math.sqrt(1.0 - psi**4 * sum(v * v for v in u))
    density = rho * lorentz * psi**6
    return [density * (lapse * u[i] - beta[i] - frame[i]) for i in range(3)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive", type=Path)
    ap.add_argument("solver", type=Path)
    ap.add_argument("--center", type=float, nargs=3, required=True)
    ap.add_argument("--radius", type=float, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.radius) or args.radius <= 0.0:
        ap.error("expected a positive finite reference radius")
    lines = (args.archive / "orbit").read_text().splitlines()
    if lines[0] not in ("SCF_TILTED_BHNS 1", "SCF_TILTED_BHNS 2") or not lines[3].startswith("equilibrium "):
        ap.error("expected a free-surface tilted archive")
    axis = list(map(float, lines[1].split()))
    orbital = float(lines[3].split()[2])
    orbital_x = next((float(v.split()[1]) for v in lines if v.startswith("orbital_x ")), 0.)
    centers = []
    for fraction in (.28, .62, .86):
        for i in range(8):
            mu = (i + .5) / 8.
            phi = i * math.pi * (3. - math.sqrt(5.)) + .27
            sine = math.sqrt(1. - mu * mu)
            for sign in (1., -1.):
                ray = (sine * math.cos(phi), sine * math.sin(phi), sign * mu)
                centers.append([a + args.radius * fraction * b for a, b in zip(args.center, ray)])

    steps = (.015, .0075)
    with tempfile.TemporaryDirectory() as work:
        points, fields = Path(work) / "points.txt", Path(work) / "fields.csv"
        with points.open("w") as f:
            for h in steps:
                for center in centers:
                    for j in range(3):
                        for offset in (-h, h):
                            p = center.copy()
                            p[j] += offset
                            print(*p, file=f)
        pmi_fd = os.getenv("PMI_FD")
        subprocess.run([str(args.solver.resolve()), str(args.archive.resolve()), "--sample",
                        str(points), str(fields)], check=True, stdout=subprocess.DEVNULL,
                       pass_fds=(int(pmi_fd),) if pmi_fd else ())
        with fields.open() as f:
            rows = csv.DictReader(f)
            for h in steps:
                errors = []
                for _ in centers:
                    div = 0.
                    for j in range(3):
                        left, right = (flux(next(rows), axis, orbital, orbital_x) for _ in range(2))
                        div += (right[j] - left[j]) / (2. * h)
                    if not math.isfinite(div):
                        raise ValueError("nonfinite current divergence")
                    errors.append(div)
                rms = math.sqrt(sum(v * v for v in errors) / len(errors))
                print(f"h {h} samples {len(errors)} div_baryon_flux "
                      f"max_abs {max(map(abs, errors)):.12g} rms {rms:.12g}")
            if next(rows, None) is not None:
                raise ValueError("unexpected extra Cartesian samples")


if __name__ == "__main__":
    main()
