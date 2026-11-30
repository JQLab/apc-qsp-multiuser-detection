"""Plot saved IBM APC-QSP, estimate-then-ML Qubit-JMLD, and ABR results.

Uses existing hardware decisions only. No simulator or IBM connection.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results_three_receivers_subfloats"
SOURCE_DIRS = {
    "1x4": ROOT.parent / "ibm_qsp_odmd_rabi_1x4_d31_r10/runs/ibm_32",
    "1x8": ROOT.parent / "ibm_qsp_odmd_rabi_1x8_d31_r60_a05/runs/ibm_32",
}
STYLE = (
    ("APC-QSP", "#0072B2", "o", "-"),
    ("Qubit-JMLD", "#D55E00", "s", (0, (4, 2))),
    ("ABR", "#8656A3", "D", (0, (5, 2, 1, 2))),
)


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def load_verified(fmt):
    state_path = SOURCE_DIRS[fmt] / "state.json"
    state = json.loads(state_path.read_text(encoding="utf8"))
    assert state["mode"] == "hardware" and state["backend"] == "ibm_fez"
    assert state["format"] == fmt and state["trials"] == 32
    redecoded_path = ROOT / f"results_{fmt}/ibm_{fmt}_qubit_jmld_by_round.csv"
    decisions_path = ROOT / f"results_{fmt}/ibm_{fmt}_qubit_jmld_trial_decisions.csv"
    redecoded = read_csv(redecoded_path)
    decisions = read_csv(decisions_path)
    jmld = {}
    for row in decisions:
        if row["method"] != "Qubit-JMLD":
            continue
        k, r, i = int(row["K"]), int(row["R"]), int(row["trial"])
        truth = state["cases"][str(k)]["truth"][i]
        assert truth == int(row["true_index"])
        assert int(row["correct"]) == int(int(row["decision_index"]) == truth)
        jmld.setdefault((k, r), []).append((i, int(row["decision_index"]) != truth))
    records = []
    for k in (2, 3):
        config = state["cases"][str(k)]
        truth = config["truth"]
        for r in range(1, int(state["R"]) + 1):
            qsp = config["QSP"]["rounds"][r-1]["map_index"]
            abr = config["Direct Rabi"]["rounds"][r-1]["map_index"]
            observed = jmld[(k, r)]
            assert sorted(i for i, _ in observed) == list(range(32))
            errors = {
                "APC-QSP": sum(a != b for a, b in zip(qsp, truth)),
                "Qubit-JMLD": sum(wrong for _, wrong in observed),
                "ABR": sum(a != b for a, b in zip(abr, truth)),
            }
            for method, wrong in errors.items():
                if method != "ABR":
                    saved = [x for x in redecoded if int(x["K"]) == k
                             and int(x["R"]) == r and x["method"] == method]
                    assert len(saved) == 1 and int(saved[0]["wrong_decisions"]) == wrong
                records.append({"case": fmt, "K": k, "A": state["A"],
                                "R": r, "method": method, "trials": 32,
                                "wrong_decisions": wrong, "block_error": wrong / 32,
                                "plotted": fmt == "1x4" or r == 1 or r % 5 == 0})
    hashes = {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in (state_path, redecoded_path, decisions_path)}
    return records, hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layout", choices=("stacked", "rows"), default="stacked")
    args = parser.parse_args()
    row_layout = args.layout == "rows"
    output = ROOT / "results_three_receivers_rows" if row_layout else OUT
    output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["STIXGeneral"],
        "mathtext.fontset": "stix", "font.size": 9,
        "axes.labelsize": 9.5, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "axes.linewidth": .7, "pdf.fonttype": 42,
        "xtick.direction": "in", "ytick.direction": "in",
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })
    all_records, hashes = [], {}
    for fmt in ("1x4", "1x8"):
        rows, sources = load_verified(fmt)
        all_records.extend(rows)
        hashes.update(sources)
        rounds = max(row["R"] for row in rows)
        width_mm, height_mm = (180, 72) if row_layout else (86.4, 112)
        fig, axes = plt.subplots(1 if row_layout else 2, 2 if row_layout else 1,
                                 figsize=(width_mm/25.4, height_mm/25.4),
                                 sharex=True, sharey=True)
        if row_layout:
            fig.subplots_adjust(left=.095, right=.985, bottom=.195, top=.82, wspace=.09)
        else:
            fig.subplots_adjust(left=.17, right=.985, bottom=.12, top=.85, hspace=.15)
        for index, (ax, k) in enumerate(zip(axes, (2, 3))):
            for method, color, marker, style in STYLE:
                selected = [row for row in rows if row["K"] == k
                            and row["method"] == method and row["plotted"]]
                xs, ys = [x["R"] for x in selected], [x["block_error"] for x in selected]
                line, = ax.plot(xs, ys, label=method, color=color, marker=marker,
                                linestyle=style, linewidth=1.3, markersize=3.7,
                                markeredgewidth=.8,
                                markerfacecolor=color if method == "APC-QSP" else "white")
                assert list(line.get_ydata()) == ys
            ax.text(.06, .08, rf"$K={k}$", transform=ax.transAxes,
                    fontsize=10, va="bottom", ha="left")
            ax.set_ylim(0, 1.04)
            ax.set_xlim(.7 if fmt == "1x4" else 0, rounds + (.3 if fmt == "1x4" else 1))
            ax.yaxis.set_major_locator(MultipleLocator(.2))
            ax.yaxis.set_minor_locator(AutoMinorLocator(2))
            ax.xaxis.set_major_locator(MultipleLocator(2 if fmt == "1x4" else 10))
            ax.xaxis.set_minor_locator(AutoMinorLocator(2))
            ax.tick_params(which="major", length=3.3, width=.6, top=True)
            ax.tick_params(which="minor", length=1.8, width=.5, top=True)
            if (row_layout and index == 1) or (not row_layout and fmt == "1x8"):
                ax.tick_params(axis="y", which="both", left=False, labelleft=False)
        if row_layout or fmt == "1x4":
            fig.supylabel("Probability of error", x=.018, y=.49 if row_layout else .47,
                          fontsize=10.5 if row_layout else 9.5)
        fig.supxlabel("Rounds", x=.54 if row_layout else .575,
                      y=.025 if row_layout else .02, fontsize=10.5 if row_layout else 9.5)
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.54, 1),
                   ncol=3 if row_layout else 1, fontsize=9.5 if row_layout else 8.5,
                   frameon=False, handlelength=2.6,
                   labelspacing=.35, handletextpad=.65)
        stem = output / ("ibm_pe_vs_R" if fmt == "1x4" else "ibm_1x8_pe_vs_R")
        fig.savefig(stem.with_suffix(".pdf"))
        fig.savefig(stem.with_suffix(".png"), dpi=450)
        plt.close(fig)
        for k in (2, 3):
            final = [(x["method"], x["wrong_decisions"], x["block_error"])
                     for x in rows if x["K"] == k and x["R"] == rounds]
            print(fmt, k, final)
    write_csv(output / "ibm_three_receivers_by_round.csv", all_records)
    write_csv(output / "final_results.csv", [r for r in all_records
              if r["R"] == (10 if r["case"] == "1x4" else 60)])
    assert set(r["method"] for r in all_records) == {x[0] for x in STYLE}
    for source, digest in hashes.items():
        assert hashlib.sha256(Path(source).read_bytes()).hexdigest() == digest
    (output / "provenance.json").write_text(json.dumps({
        "hardware": "ibm_fez", "source_sha256": hashes,
        "sources_unchanged": True, "new_ibm_jobs": False,
        "new_simulation": False, "trials_per_K": 32,
        "methods": [x[0] for x in STYLE],
        "Qubit-JMLD": "Saved estimate-then-ML decisions from NA-ODMD real/imaginary counts; Gaussian approximate likelihood, not exact raw-count ML",
        "query_budget": "31 signal queries per method per round; elapsed durations and readouts differ",
        "width_mm_each": width_mm, "height_mm_each": height_mm,
        "layout": args.layout,
        "one_by_eight_plotting": "Round 1 and every fifth round; complete results retained in CSV"
    }, indent=2), encoding="utf8")


if __name__ == "__main__":
    main()
