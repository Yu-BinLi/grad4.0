#!/usr/bin/env python3
"""Plot exact energies from the matched CU benchmarks; do not rerun optimizers."""
import csv
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter, MultipleLocator

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "figures"
SEEDS = (1731, 2718)
STYLE = {
    "sr": dict(label="SR", color="#0072B2", marker="o"),
    "random_sign": dict(label="Gradient (random sign)", color="#D55E00", marker="s"),
}


def read_run(seed):
    path = ROOT / "docs" / "cu-validation" / "runs" / ("cu-d2-seed%d" % seed) / "benchmark.log"
    lines = path.read_text(encoding="utf-8").splitlines()
    assert "# n=4 D=2 Dc=4 ranks=2 samples_per_rank=32" in lines
    assert any("fixture_mode=F" in line for line in lines)
    records = list(csv.DictReader(line for line in lines if line and not line.startswith("#")))
    series = {}
    for algorithm in STYLE:
        rows = [row for row in records if row["algorithm"].strip() == algorithm]
        x = [int(row["iteration"]) for row in rows]
        y = [float(row["exact_energy_per_site"]) for row in rows]
        assert x == list(range(21)), (path, algorithm, x)
        assert all(int(row["exact_evaluated"]) == 1 and int(row["solver_status"]) == 0 for row in rows)
        assert all(math.isfinite(value) for value in y)
        assert [int(row["total_samples"]) for row in rows] == [64 * k for k in x]
        series[algorithm] = (x, y)
    assert len(records) == 42
    assert series["sr"][1][0] == series["random_sign"][1][0]
    return series, {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.labelsize": 11, "axes.titlesize": 11,
        "axes.linewidth": 0.8, "xtick.direction": "out", "ytick.direction": "out",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.facecolor": "white",
    })
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.7), sharey=True)
    fig.subplots_adjust(left=0.115, right=0.98, bottom=0.19, top=0.75, wspace=0.10)
    fig.suptitle("SR vs gradient optimization", y=0.965, fontsize=16, fontweight="semibold")
    fig.text(0.5, 0.875,
             r"$4\times4$ PBC  |  $D=2,\ D_c=4$  |  $J_2/J_1=0.5$  |  Cluster-update initial tensors",
             ha="center", fontsize=10.5, color="#444444")
    flat_rows, sources, final_energies = [], [], {}
    for ax, seed in zip(axes, SEEDS):
        series, source = read_run(seed)
        sources.append(source)
        final_energies[str(seed)] = {}
        for algorithm, style in STYLE.items():
            x, y = series[algorithm]
            ax.plot(x, y, linewidth=1.8, markersize=3.7, markeredgewidth=0,
                    zorder=3, **style)
            flat_rows.extend((seed, algorithm, iteration, energy) for iteration, energy in zip(x, y))
            final_energies[str(seed)][algorithm] = y[-1]
        ax.set_title("Seed %d" % seed, pad=12, loc="left", fontweight="semibold")
        ax.set_xlim(-0.35, 20.7)
        ax.set_ylim(-0.49665, -0.49265)
        ax.xaxis.set_major_locator(MultipleLocator(5))
        ax.yaxis.set_major_locator(MultipleLocator(0.001))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
        ax.grid(axis="y", color="#E4E8EC", linewidth=0.7, zorder=0)
        ax.set_xlabel("Iteration")
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#697078")
        ax.legend(loc="upper right", frameon=False, fontsize=9, handlelength=2.3)
    axes[0].set_ylabel(r"Energy per site, $E/N$")
    fig.text(0.5, 0.055,
             r"Exact energies in the $S^z=0$ sector  |  64 samples per update  |  Lines connect measured iterations",
             ha="center", fontsize=9, color="#555555")
    stem = OUT / "cu_energy_vs_iteration"
    for extension in ("png", "pdf", "svg"):
        fig.savefig(stem.with_suffix("." + extension), dpi=240)
    plt.close(fig)
    with stem.with_suffix(".csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("seed", "algorithm", "iteration", "exact_energy_per_site"))
        writer.writerows(flat_rows)
    metadata = {
        "sources": sources, "energy": "Independent exact Sz=0 energy per site of state k after k updates",
        "physical_lattice": [4, 4], "D": 2, "Dc": 4, "samples_per_update": 64,
        "SR": {"total_energy_force": True, "step": 0.02, "shift": 0.001},
        "gradient": {"algorithm": "random_sign", "step": 0.003},
        "smoothing": False, "points": len(flat_rows), "final_energies": final_energies,
        "outputs": [str(stem.with_suffix("." + ext)) for ext in ("png", "pdf", "svg", "csv")],
    }
    stem.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
