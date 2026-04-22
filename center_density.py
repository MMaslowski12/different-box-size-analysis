#!/usr/bin/env python3
# Center (x≈0) water density: total over all frames, plus 10 block averages in time.
import argparse
import pathlib
import re
import sys

BLOCK_DENS = re.compile(r"^#\s*block_densities_10\s+(.+)")


def center_density_from_dat(dat_path):
    """Return (total_dens, block_dens_10 or None) from a VMD box_*.dat; blocks if center run."""
    best_abs = None
    best_d = None
    blocks = None
    with open(dat_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            m = BLOCK_DENS.match(s)
            if m:
                blocks = [float(x) for x in m.group(1).split()]
                continue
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
    return best_d, blocks if blocks and len(blocks) == 10 else None


def main():
    """Print total and optional 10 block densities; return exit status."""
    p = argparse.ArgumentParser(
        description="Center (15 Å) density: all-frames mean and 10 equal time-block means."
    )
    p.add_argument(
        "sim_dir",
        type=pathlib.Path,
        help="MD folder with box_15A.dat (e.g. after run.sh / VMD).",
    )
    p.add_argument(
        "--box",
        type=float,
        default=15.0,
        help="box side in Å; picks box_<N>A.dat (default: 15).",
    )
    p.add_argument(
        "--total-only",
        action="store_true",
        help="print only the all-frames average (one number).",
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
    total, blocks = center_density_from_dat(pth)
    if args.total_only:
        print(f"{total:.6f}")
        return 0
    print(f"{total:.6f}")
    if blocks is not None:
        print(" ".join(f"{b:.6f}" for b in blocks))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
