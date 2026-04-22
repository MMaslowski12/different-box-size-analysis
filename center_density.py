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


def write_block_plot(total, blocks, out_path):
    """Save bar + red mean line for the 10 time-block center densities."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = list(range(1, 11))
    fig, ax = plt.subplots(figsize=(7.0, 4.25), dpi=150)
    fig.patch.set_facecolor("#fafafa")
    ax.set_facecolor("#f6f6f6")
    ax.bar(
        x,
        blocks,
        color="#3d7fbf",
        edgecolor="white",
        linewidth=0.6,
        width=0.78,
        zorder=2,
    )
    ax.axhline(
        float(total),
        color="#c0392b",
        linewidth=2.2,
        zorder=3,
        label="All-frames mean",
    )
    all_y = list(blocks) + [float(total)]
    ypad = 0.12 * (max(all_y) - min(all_y) + 1e-12)
    ax.set_ylim(min(all_y) - ypad, max(all_y) + ypad)
    ax.set_xlabel("Time block (1 = start, 10 = end)")
    ax.set_ylabel("Density (molec/Å³)")
    ax.set_xticks(x)
    ax.grid(True, axis="y", color="#d8d8d8", linewidth=0.6, zorder=0, linestyle="--", alpha=0.85)
    ax.set_axisbelow(True)
    ax.legend(frameon=True, loc="best", facecolor="white", edgecolor="#cccccc", framealpha=0.95)
    ax.set_title("15 Å center box: block means vs. full average")
    fig.tight_layout()
    out_path = pathlib.Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_path), bbox_inches="tight", dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def write_block_plot_pct(total, blocks, out_path):
    """Save block means as % of all-frames mean; red line at 100%."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t = float(total)
    if abs(t) < 1e-30:
        raise ValueError("all-frames mean is ~0; cannot plot % of average")
    pct = [100.0 * float(b) / t for b in blocks]
    x = list(range(1, 11))
    fig, ax = plt.subplots(figsize=(7.0, 4.25), dpi=150)
    fig.patch.set_facecolor("#fafafa")
    ax.set_facecolor("#f6f6f6")
    ax.bar(
        x,
        pct,
        color="#2d8a6e",
        edgecolor="white",
        linewidth=0.6,
        width=0.78,
        zorder=2,
    )
    ax.axhline(
        100.0,
        color="#c0392b",
        linewidth=2.2,
        zorder=3,
        label="All-frames mean (100%)",
    )
    all_y = pct + [100.0]
    ypad = 0.12 * (max(all_y) - min(all_y) + 1e-12)
    ax.set_ylim(min(all_y) - ypad, max(all_y) + ypad)
    ax.set_xlabel("Time block (1 = start, 10 = end)")
    ax.set_ylabel("% of all-frames mean")
    ax.set_xticks(x)
    ax.grid(True, axis="y", color="#d8d8d8", linewidth=0.6, zorder=0, linestyle="--", alpha=0.85)
    ax.set_axisbelow(True)
    ax.legend(frameon=True, loc="best", facecolor="white", edgecolor="#cccccc", framealpha=0.95)
    ax.set_title("15 Å center box: block means as % of full average")
    fig.tight_layout()
    out_path = pathlib.Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_path), bbox_inches="tight", dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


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
    p.add_argument(
        "--plot",
        action="store_true",
        help="save block_densities.png and block_densities_pct.png (bars + red line; %% of mean).",
    )
    p.add_argument(
        "--plot-to",
        type=pathlib.Path,
        default=None,
        help="primary PNG for --plot (default: <sim_dir>/block_densities.png); _pct sibling for %% plot.",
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
    if args.plot:
        if blocks is None:
            print("no block_densities_10 in .dat; cannot --plot", file=sys.stderr)
            return 1
        out = (args.plot_to or (sim / "block_densities.png")).resolve()
        out_pct = out.with_name(out.stem + "_pct" + out.suffix)
        try:
            write_block_plot(total, blocks, out)
            write_block_plot_pct(total, blocks, out_pct)
        except ImportError as e:
            print("matplotlib not installed:", e, file=sys.stderr)
            return 1
        except OSError as e:
            print("plot save failed:", e, file=sys.stderr)
            return 1
        except ValueError as e:
            print(e, file=sys.stderr)
            return 1
        print(str(out), file=sys.stderr)
        print(str(out_pct), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
