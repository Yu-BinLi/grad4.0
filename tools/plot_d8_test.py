#!/usr/bin/env python3
"""Plot D8 short-run MC diagnostics and independent endpoint evaluations."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FormatStrFormatter, MaxNLocator, MultipleLocator

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs" / "d8-validation"
OUT = ROOT / "docs" / "figures"
COLORS = {"sr": "#0072B2", "gradient": "#D55E00"}
EVAL_NAMES = (
    ("initial", "Initial CU", "d8dc10-eval-initial-s2718-n256-20261115"),
    ("sr", "SR\n10 steps", "d8dc10-eval-sr-final-s2718-n256-20261115"),
    ("gradient", "Gradient\n10 steps", "d8dc10-eval-gradient-final-s2718-n256-20261115"),
)


def evaluation(method, label, name):
    folder = DATA / name
    manifest = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    assert manifest["returncode"] == 0
    settings, config = manifest["settings"], manifest["build"]
    assert (config["D"], config["DC"], config["lattice_size"]) == (8, 10, 4)
    assert settings["PBC_METHOD"] == "energy"
    assert int(settings["PBC_SAMPLES"]) == 128 and int(settings["PBC_SEED"]) == 2718
    assert int(settings["PBC_THERMAL_SWEEPS"]) == 30
    assert manifest["command"][manifest["command"].index("-n") + 1] == "2"
    lines = (folder / "energy_diagnostics.txt").read_text(encoding="utf-8").splitlines()
    rows = [[float(token.replace("D", "e")) for token in line.split()]
            for line in lines if line.strip() and not line.lstrip().startswith("#")]
    assert len(rows) == 1 and len(rows[0]) == 9 and all(np.isfinite(rows[0]))
    fields = "count energy variance sem_naive sem_block ess tau_int block_size block_count".split()
    record = dict(zip(fields, rows[0]))
    assert record["count"] == 256 and record["sem_block"] >= 0
    mean = float((folder / "Energy_out.txt").read_text().strip())
    sem = float((folder / "var.txt").read_text().strip())
    assert mean == record["energy"] and sem == record["sem_block"]
    audit = json.loads((DATA / "native-input-audit.json").read_text())
    expected = (audit["native_input"]["sha256"] if method == "initial"
                else audit["checkpoint_hashes"][method]["10"]["sha256"])
    assert manifest["input_sha256"] == expected
    record.update(method=method, label=label, input_sha256=expected, directory=str(folder),
                  wall_seconds=manifest["wall_seconds"])
    return record


def main():
    summary = json.loads((DATA / "summary.json").read_text(encoding="utf-8"))
    assert summary["status"] == "passed"
    with (DATA / "trajectory.csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    energy_column = "energy_per_site" if "energy_per_site" in rows[0] else "energy"
    evaluations = [evaluation(*item) for item in EVAL_NAMES]
    ref = json.loads((DATA / "exact_hamiltonian_reference.json").read_text())
    ground = ref["energies_per_site"][0]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.labelsize": 11,
                         "axes.linewidth": 0.8, "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.0), sharey=True,
                             gridspec_kw={"width_ratios": [1.8, 1]})
    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.22, top=0.71, wspace=0.13)
    fig.suptitle("D = 8: SR vs gradient optimization", y=0.96, fontsize=16, fontweight="bold")
    fig.text(0.5, 0.875, r"$4\times4$ PBC  |  $D_c=10$  |  $J_2/J_1=0.5$  |  Cluster-update initial tensors",
             ha="center", color="#444444")
    lower, upper = [ground], [ground]
    for method, marker, label in (("sr", "o", "SR"), ("gradient", "s", "Gradient (random sign)")):
        selected = [row for row in rows if row["method"] == method]
        x = np.array([int(row["state"]) for row in selected])
        y = np.array([float(row[energy_column]) for row in selected])
        sem = np.array([float(row["sem_block"]) for row in selected])
        assert list(x) == list(range(11))
        axes[0].errorbar(x, y, yerr=sem, color=COLORS[method], marker=marker,
                        linewidth=1.6, markersize=4, elinewidth=0.8, capsize=2, label=label)
        lower.extend((y - sem).tolist())
        upper.extend((y + sem).tolist())
    for x, record in enumerate(evaluations):
        color = COLORS.get(record["method"], "#687078")
        axes[1].errorbar(x, record["energy"], yerr=record["sem_block"], color=color, marker="o",
                        markersize=6, capsize=4, elinewidth=1.3, linestyle="none")
        lower.append(record["energy"] - record["sem_block"])
        upper.append(record["energy"] + record["sem_block"])
    for ax in axes:
        ax.axhline(ground, color="#70777E", linestyle="--", linewidth=1, label="ED reference")
        ax.grid(axis="y", color="#E5E8EC", linewidth=0.7)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#697078")
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
        ax.yaxis.set_major_locator(MultipleLocator(0.005))
    span = max(upper) - min(lower)
    axes[0].set_ylim(min(lower) - 0.08 * span, max(upper) + 0.08 * span)
    axes[0].set_title("Optimization trajectory", loc="left", pad=12, fontweight="bold")
    axes[0].set_xlim(-0.25, 10.35)
    axes[0].xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
    axes[0].set_xlabel("Iteration")
    axes[0].set_ylabel(r"Energy per site, $E/N$")
    handles, labels = axes[0].get_legend_handles_labels()
    legend_items = dict(zip(labels, handles))
    legend_labels = ["SR", "Gradient (random sign)", "ED reference"]
    fig.legend([legend_items[label] for label in legend_labels], legend_labels,
               frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(0.5, 0.835), ncol=3)
    axes[1].set_title("Independent evaluation", loc="left", pad=12, fontweight="bold")
    axes[1].set_xlim(-0.5, 2.5)
    axes[1].set_xticks(range(3), [record["label"] for record in evaluations])
    fig.text(0.5, 0.085,
             "Trajectory: 64 samples/state, short-chain SEM  |  Evaluation: 256 samples/state, blocking SEM",
             ha="center", fontsize=9, color="#555555")
    fig.text(0.5, 0.035, r"Approximate TRG energies; error bars are $\pm1$ SEM and do not include cutoff bias.",
             ha="center", fontsize=9, color="#555555")
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / "d8dc10_energy_vs_iteration"
    for extension in ("png", "pdf", "svg"):
        fig.savefig(stem.with_suffix("." + extension), dpi=240, facecolor="white")
    plt.close(fig)
    output = {"evaluations": evaluations, "ED_energy_per_site": ground,
              "note": "Same evaluation seed/settings; reported SEM does not quantify TRG cutoff bias or prove equilibration."}
    (DATA / "independent_evaluations.json").write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
