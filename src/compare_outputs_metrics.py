#!/usr/bin/env python3
# Compare any number of run metrics files and generate minimal cross-run outputs.
import argparse
import json
import math
import pathlib


def read_metrics(path):
    """Return dict with run name, mean, sem, and stationarity from metrics JSON."""
    data = json.loads(pathlib.Path(path).read_text(encoding="utf-8"))
    return {
        "name": pathlib.Path(path).parent.name.replace("output_", ""),
        "mean": float(data["mean_density"]),
        "sem": None if data["sem"] is None else float(data["sem"]),
        "stationary": bool(data["stationarity"]["stationary"]),
        "stationarity_pvalue": float(data["stationarity"]["pvalue"]),
    }


def pair_stat(a, b):
    """Return delta, propagated SEM, and delta/SEM for two runs."""
    delta = b["mean"] - a["mean"]
    if a["sem"] is None or b["sem"] is None:
        return delta, None, None
    sem_d = math.sqrt(a["sem"] ** 2 + b["sem"] ** 2)
    if sem_d < 1e-30:
        return delta, sem_d, None
    return delta, sem_d, delta / sem_d


def sample_std(xs):
    """Return sample std (ddof=1), or 0 for len<2."""
    if len(xs) < 2:
        return 0.0
    m = sum(xs) / len(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def write_mean_sem_plot(runs, out_path):
    """Save means with SEM error bars for all runs."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    xs = list(range(1, len(runs) + 1))
    means = [r["mean"] for r in runs]
    sems = [0.0 if r["sem"] is None else r["sem"] for r in runs]
    labels = [r["name"] for r in runs]
    fig, ax = plt.subplots(figsize=(max(7.0, 1.2 * len(runs)), 4.4), dpi=150)
    fig.patch.set_facecolor("#fafafa")
    ax.set_facecolor("#f6f6f6")
    ax.errorbar(xs, means, yerr=sems, fmt="o", color="#2d6ea3", ecolor="#1f2f3f", capsize=4, markersize=6)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, rotation=20, ha="right")
    ax.set_xlabel("Run")
    ax.set_ylabel("Mean density (molec/A^3)")
    ax.set_title("Run means with +/- SEM")
    ax.grid(True, axis="y", color="#d8d8d8", linestyle="--", linewidth=0.6, alpha=0.85)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_path), bbox_inches="tight", dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def main():
    """Build minimal cross-run comparison outputs."""
    p = argparse.ArgumentParser(description="Compare N metrics.json files with uncertainty propagation.")
    p.add_argument("metrics", nargs="+", type=pathlib.Path, help="Paths to metrics.json files.")
    p.add_argument("--outdir", type=pathlib.Path, required=True, help="Output folder for summary files/plots.")
    args = p.parse_args()

    if len(args.metrics) < 2:
        raise SystemExit("need at least 2 metrics files")

    runs = [read_metrics(pth) for pth in args.metrics]
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    lines = []
    for r in runs:
        sem_txt = "NA" if r["sem"] is None else f"{r['sem']:.6g}"
        lines.append(f"run={r['name']} mean={r['mean']:.6f} sem={sem_txt} stationary={r['stationary']} p={r['stationarity_pvalue']:.6g}")

    if len(runs) >= 5:
        means = [r["mean"] for r in runs]
        cross_sem = sample_std(means) / math.sqrt(len(runs))
        lines.append(f"cross_run_sem (n={len(runs)}) = {cross_sem:.6g}")

    lines.append("")
    lines.append("pairs:")
    for i in range(len(runs)):
        for j in range(i + 1, len(runs)):
            a = runs[i]
            b = runs[j]
            d, s, z = pair_stat(a, b)
            s_txt = "NA" if s is None else f"{s:.6g}"
            z_txt = "NA" if z is None else f"{z:.6g}"
            lines.append(f"{a['name']} vs {b['name']}: delta={d:+.6f} SEM_delta={s_txt} delta/SEM_delta={z_txt}")

    (outdir / "pairwise_stats.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    write_mean_sem_plot(runs, outdir / "means_with_sem.png")


if __name__ == "__main__":
    main()
