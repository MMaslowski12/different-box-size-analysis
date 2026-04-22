#!/usr/bin/env python3
# Print center (x≈0) water density in molec/Å³ from a VMD box_*.dat file.
import argparse
import pathlib
import sys


def center_density_from_dat(dat_path):
    """Return molec/Å³ at the x_center closest to 0 from one VMD .dat file."""
    best_abs = None
    best_d = None
    with open(dat_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 3:
                continue
            x = float(parts[0])
            d = float(parts[2])
            ax = abs(x)
            if best_abs is None or ax < best_abs - 1e-12:
                best_abs = ax
                best_d = d
    if best_d is None:
        raise ValueError("no numeric rows in " + str(dat_path))
    return best_d


def main():
    """Print center density to stdout, return exit status."""
    p = argparse.ArgumentParser(
        description="Print density (molec/Å³) for the analysis box at x ≈ 0 from box_*A.dat."
    )
    p.add_argument(
        "sim_dir",
        type=pathlib.Path,
        help="MD folder containing box_15A.dat (e.g. after run.sh / VMD).",
    )
    p.add_argument(
        "--box",
        type=float,
        default=15.0,
        help="box side in Å; picks box_<N>A.dat (default: 15).",
    )
    args = p.parse_args()
    sim = args.sim_dir.resolve()
    if not sim.is_dir():
        print("not a directory:", sim, file=sys.stderr)
        return 2
    name = f"box_{args.box:.0f}A.dat"
    pth = sim / name
    if not pth.is_file():
        print("missing", pth, "— run run.sh on this folder first.", file=sys.stderr)
        return 1
    d = center_density_from_dat(pth)
    print(f"{d:.6f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
