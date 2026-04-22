#!/usr/bin/env python3
# Compute center density stats from VMD output, including stationarity and block SEM diagnostics.
import argparse
import json
import math
import pathlib
import sys

from scipy import stats


def read_frame_densities(path):
    """Read per-frame densities from box_<N>A_frames.dat."""
    vals = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 2:
                continue
            vals.append(float(parts[1]))
    if not vals:
        raise ValueError(f"no per-frame densities in {path}")
    return vals


def split_blocks(values, n_blocks):
    """Split values into n contiguous blocks as evenly as possible."""
    n = len(values)
    base = n // n_blocks
    rem = n % n_blocks
    out = []
    i0 = 0
    for b in range(n_blocks):
        sz = base + (1 if b < rem else 0)
        out.append(values[i0 : i0 + sz])
        i0 += sz
    return out


def mean(xs):
    """Return arithmetic mean."""
    return sum(xs) / len(xs)


def sample_std(xs):
    """Return sample std (ddof=1), or 0 for len<2."""
    if len(xs) < 2:
        return 0.0
    m = mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def linreg_stationarity(values):
    """Return slope, pvalue, and pass flag from linear trend test."""
    x = list(range(len(values)))
    res = stats.linregress(x, values)
    return {"slope": float(res.slope), "pvalue": float(res.pvalue), "stationary": bool(res.pvalue >= 0.05)}


def block_stats(values, n_blocks):
    """Return block means, per-block SEMs, and SEM across block means."""
    blocks = split_blocks(values, n_blocks)
    means = [mean(b) if b else 0.0 for b in blocks]
    sem_each = []
    for b in blocks:
        sem_each.append(0.0 if len(b) < 2 else sample_std(b) / math.sqrt(len(b)))
    sem_blocks = sample_std(means) / math.sqrt(n_blocks) if n_blocks > 1 else 0.0
    return {"means": means, "sem_each": sem_each, "sem": sem_blocks}


def build_bse_block_counts(n_frames):
    """Return many valid block counts for BSE reference curve."""
    upper = max(2, n_frames - 1)
    # Maximum dense domain: every valid block count up to n_frames-1.
    return list(range(2, upper + 1))


def write_cumulative_plot(values, out_path):
    """Save cumulative mean vs frame index."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    running = []
    s = 0.0
    for i, v in enumerate(values, start=1):
        s += v
        running.append(s / i)
    x = list(range(1, len(values) + 1))
    fig, ax = plt.subplots(figsize=(7.2, 4.3), dpi=150)
    fig.patch.set_facecolor("#fafafa")
    ax.set_facecolor("#f6f6f6")
    ax.plot(x, running, color="#2d6ea3", linewidth=1.7)
    ax.set_xlabel("Frame index (post-equilibration)")
    ax.set_ylabel("Cumulative mean density (molec/A^3)")
    ax.set_title("Cumulative mean convergence")
    ax.grid(True, axis="both", color="#d8d8d8", linestyle="--", linewidth=0.6, alpha=0.85)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_path), bbox_inches="tight", dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def write_block_plot_with_errors(means, sem_total, total_mean, out_path):
    """Save block means plus one global SEM error bar on the mean."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = list(range(1, len(means) + 1))
    fig, ax = plt.subplots(figsize=(7.0, 4.25), dpi=150)
    fig.patch.set_facecolor("#fafafa")
    ax.set_facecolor("#f6f6f6")
    ax.bar(x, means, color="#3d7fbf", edgecolor="white", linewidth=0.6, width=0.78, zorder=2)
    ax.axhline(float(total_mean), color="#c0392b", linewidth=2.0, zorder=4, label="All-frames mean")
    # One global uncertainty bar for the mean: SEM over block means.
    x_mid = 0.5 * (1 + len(means))
    ax.errorbar([x_mid], [total_mean], yerr=[sem_total], fmt="o", color="#c0392b", ecolor="#c0392b", elinewidth=1.8, capsize=5, markersize=0, zorder=5, label="Mean ± SEM")
    all_y = list(means) + [float(total_mean)]
    ypad = 0.12 * (max(all_y) - min(all_y) + 1e-12)
    ax.set_ylim(min(all_y) - ypad, max(all_y) + ypad)
    ax.set_xlabel(f"Time block (1 = start, {len(means)} = end)")
    ax.set_ylabel("Density (molec/A^3)")
    ax.set_title(f"{len(means)}-block means with global mean ± SEM")
    ax.set_xticks(x)
    ax.grid(True, axis="y", color="#d8d8d8", linewidth=0.6, linestyle="--", alpha=0.85)
    ax.legend(frameon=True, loc="best", facecolor="white", edgecolor="#cccccc", framealpha=0.95)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_path), bbox_inches="tight", dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def write_bse_plot(sem_by_blocks, out_path):
    """Save simple BSE curve across many block counts."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    xs = sorted(sem_by_blocks)
    ys = [sem_by_blocks[k] for k in xs]
    fig, ax = plt.subplots(figsize=(7.0, 4.2), dpi=150)
    fig.patch.set_facecolor("#fafafa")
    ax.set_facecolor("#f6f6f6")
    ax.plot(xs, ys, marker="o", markersize=3.6, linewidth=1.6, color="#6b4f9c")
    ax.set_xlabel("Number of blocks (n)")
    ax.set_ylabel("SEM from block means")
    ax.set_title("BSE plot")
    ax.grid(True, axis="both", color="#d8d8d8", linestyle="--", linewidth=0.6, alpha=0.85)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_path), bbox_inches="tight", dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def write_metrics_json(metrics, path):
    """Write machine-readable metrics JSON."""
    path.write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main():
    """Compute stationarity-gated uncertainty metrics and plots."""
    p = argparse.ArgumentParser(description="Center density analysis with stationarity and block SEM diagnostics.")
    p.add_argument("sim_dir", type=pathlib.Path, help="Output folder containing box_<N>A.dat and box_<N>A_frames.dat.")
    p.add_argument("--box", type=float, default=15.0, help="Box side in A (default: 15).")
    p.add_argument("--equil-skip", type=int, default=0, help="Number of initial frames to discard as equilibration.")
    p.add_argument("--plot", action="store_true", help="Write diagnostic plots.")
    p.add_argument("--total-only", action="store_true", help="Print only all-frames mean (legacy).")
    args = p.parse_args()

    sim = args.sim_dir.resolve()
    if not sim.is_dir():
        print("not a directory:", sim, file=sys.stderr)
        return 2

    dat_path = sim / f"box_{args.box:.0f}A.dat"
    frame_path = sim / f"box_{args.box:.0f}A_frames.dat"
    if not dat_path.is_file() or not frame_path.is_file():
        print("missing", dat_path if not dat_path.is_file() else frame_path, file=sys.stderr)
        return 1

    vals = read_frame_densities(frame_path)
    if args.equil_skip < 0:
        print("equil-skip must be >= 0", file=sys.stderr)
        return 2
    if args.equil_skip >= len(vals):
        print("equil-skip removes all frames", file=sys.stderr)
        return 2
    vals_used = vals[args.equil_skip :]

    total_mean = mean(vals_used)
    stationarity = linreg_stationarity(vals_used)

    metrics = {
        "box_A": float(args.box),
        "equil_skip": int(args.equil_skip),
        "n_frames_total": int(len(vals)),
        "n_frames_used": int(len(vals_used)),
        "mean_density": float(total_mean),
        "stationarity": stationarity,
        "uq_skipped": False,
        "main_n_blocks": 60,
        "sem": None,
        "ci95": None,
        "block_stats": {},
    }

    if not stationarity["stationary"]:
        metrics["uq_skipped"] = True
        print("WARNING: stationarity failed (p < 0.05); uncertainty quantification skipped.", file=sys.stderr)
    else:
        sem_by_blocks = {}
        block_stats_all = {}
        for nb in build_bse_block_counts(len(vals_used)):
            bs = block_stats(vals_used, nb)
            sem_by_blocks[nb] = float(bs["sem"])
            block_stats_all[str(nb)] = {"means": [float(x) for x in bs["means"]], "sem_each": [float(x) for x in bs["sem_each"]], "sem": float(bs["sem"])}

        sem_main = sem_by_blocks[60]
        t95 = float(stats.t.ppf(0.975, df=60 - 1))
        ci_half = t95 * sem_main
        metrics["sem"] = float(sem_main)
        metrics["ci95"] = {"low": float(total_mean - ci_half), "high": float(total_mean + ci_half), "t_coverage": t95}
        metrics["block_stats"] = block_stats_all

        if args.plot:
            try:
                bmain = block_stats_all["60"]
                write_block_plot_with_errors(bmain["means"], sem_main, total_mean, sim / "block_densities.png")
                write_bse_plot(sem_by_blocks, sim / "bse_plot.png")
            except ImportError as e:
                print("matplotlib not installed:", e, file=sys.stderr)
                return 1
            except OSError as e:
                print("plot save failed:", e, file=sys.stderr)
                return 1

    if args.plot:
        try:
            write_cumulative_plot(vals_used, sim / "cumulative_mean.png")
        except ImportError as e:
            print("matplotlib not installed:", e, file=sys.stderr)
            return 1
        except OSError as e:
            print("plot save failed:", e, file=sys.stderr)
            return 1

    write_metrics_json(metrics, sim / "metrics.json")

    if args.total_only:
        print(f"{total_mean:.6f}")
        return 0
    print(f"{total_mean:.6f}")
    if not metrics["uq_skipped"]:
        print(" ".join(f"{b:.6f}" for b in metrics["block_stats"]["60"]["means"]))
    else:
        print("NA")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
