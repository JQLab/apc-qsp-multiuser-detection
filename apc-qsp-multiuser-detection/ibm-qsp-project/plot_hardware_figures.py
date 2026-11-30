"""Restyle saved-data figures, without simulation or IBM connections."""
from pathlib import Path
import csv
import hashlib
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator, LogLocator, LogFormatterMathtext
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'rebuilt_figures'
SOURCE = ROOT
HASHES = {}
AUDIT = []
STYLE = {
    'APC-QSP': ('#0072B2', 'o', '-'),
    'Qubit-JMLD': ('#D55E00', 's', '--'),
    'ABR': ('#8656A3', 'D', '-.'),
}

def read_csv(path):
    HASHES[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open(newline='', encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))

def canvas(top=.79, bottom=.19, gap=.12):
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.8), sharey=True)
    fig.subplots_adjust(left=.145, right=.985, bottom=bottom, top=top, wspace=gap)
    for ax in axes:
        ax.tick_params(which='major', length=5, width=1.3, pad=6)
        ax.minorticks_off()
    axes[1].tick_params(axis='y', left=False, labelleft=False)
    return fig, axes

def plot_line(ax, x, y, *, file, audit_label, **kwargs):
    line, = ax.plot(x, y, **kwargs)
    assert np.array_equal(np.asarray(line.get_xdata()), np.asarray(x))
    assert np.array_equal(np.asarray(line.get_ydata()), np.asarray(y))
    AUDIT.append({'figure': file, 'series': audit_label, 'points': len(x),
                  'x': list(map(float, x)), 'y': list(map(float, y))})
    return line

def save(fig, stem):
    assert all(not ax.get_title() for ax in fig.axes)
    fig.savefig(OUT / (stem + '_large_text.pdf'))
    fig.savefig(OUT / (stem + '_large_text.png'), dpi=200)
    plt.close(fig)

def plot_pe(rows, fmt):
    stem = 'ibm_pe_vs_R' if fmt == '1x4' else 'ibm_1x8_pe_vs_R'
    fig, axes = canvas(top=.80)
    for ax, k in zip(axes, (2, 3)):
        for label, (color, marker, ls) in STYLE.items():
            sub = sorted((r for r in rows if r['case'] == fmt and int(r['K']) == k
                          and r['method'] == label and r['plotted'] == 'True'),
                         key=lambda r: int(r['R']))
            x = [int(r['R']) for r in sub]
            y = [float(r['block_error']) for r in sub]
            plot_line(ax, x, y, file=stem, audit_label=f'{label}, K={k}',
                color=color, marker=marker, linestyle=ls, label=label,
                linewidth=2.3, markersize=6, markeredgewidth=1.1,
                markerfacecolor=color if label == 'APC-QSP' else 'white')
        ax.set(ylim=(0, 1.04), yticks=[0, .25, .5, .75, 1],
               xlim=(.7, 10.3) if fmt == '1x4' else (0, 61),
               xticks=[1, 4, 7, 10] if fmt == '1x4' else [0, 20, 40, 60])
        ax.text(.05, .07, f'$K={k}$', transform=ax.transAxes, fontsize=20)
    fig.supylabel('Probability of error', x=.025, y=.48, fontsize=24)
    fig.supxlabel('Rounds', x=.56, y=.035, fontsize=24)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(.56, .995),
               ncol=3, fontsize=18, frameon=False, handlelength=1.8,
               columnspacing=1.2)
    save(fig, stem)

def plot_posterior(rows, fmt):
    stem = 'ibm_posterior_vs_R' if fmt == '1x4' else 'ibm_1x8_posterior_vs_R'
    fig, axes = canvas(top=.79)
    methods = [('QSP', 'APC-QSP', '#1767a3', 'o'),
               ('Direct Rabi', 'ABR', '#793f9c', '^')]
    for ax, k in zip(axes, (2, 3)):
        for method, label, color, marker in methods:
            sub = sorted((r for r in rows if int(r['K']) == k and r['method'] == method),
                         key=lambda r: int(r['R']))
            x = [int(r['R']) for r in sub]
            for field, ls in [('mean_max_posterior', '-'), ('mean_true_posterior', '--')]:
                y = [float(r[field]) for r in sub]
                plot_line(ax, x, y, file=stem, audit_label=f'{label}, K={k}, {field}',
                    color=color, linestyle=ls, linewidth=2.3,
                    marker=marker if ls == '-' else None, markersize=5.5,
                    markevery=1 if fmt == '1x4' else 5)
        ax.set(ylim=(0, 1.02), yticks=[0, .25, .5, .75, 1],
               xlim=(.8, 10.2) if fmt == '1x4' else (0, 60.5),
               xticks=[1, 4, 7, 10] if fmt == '1x4' else [0, 20, 40, 60])
        text_x, qsp_y, abr_y = (.40, .22, .11) if fmt == '1x4' else (.04, .94, .82)
        ax.text(text_x, qsp_y, 'APC-QSP', color='#1767a3', fontsize=17,
                va='top', transform=ax.transAxes)
        ax.text(text_x, abr_y, 'ABR', color='#793f9c', fontsize=17,
                va='top', transform=ax.transAxes)
        ax.text(.94, .06 if fmt == '1x4' else .94, f'$K={k}$', fontsize=20,
                ha='right', va='bottom' if fmt == '1x4' else 'top', transform=ax.transAxes)
        ax.grid(alpha=.18, linewidth=.6)
    fig.supylabel('Posterior probability', x=.025, y=.48, fontsize=24)
    fig.supxlabel('Rounds', x=.56, y=.035, fontsize=24)
    handles = [Line2D([0], [0], color='#333333', lw=2.3, marker='o', label='Max Pr'),
               Line2D([0], [0], color='#333333', lw=2.3, ls='--', label='True Pr')]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(.56, .995),
               ncol=2, frameon=False, fontsize=20)
    save(fig, stem)

def plot_timing(rows, fmt='1x8'):
    stem = 'ibm_timing_components_bar' if fmt == '1x4' else 'ibm_1x8_timing_components_bar'
    rounds = 10 if fmt == '1x4' else 60
    upper = 2000 if fmt == '1x4' else 10000
    fig, axes = canvas(top=.78, bottom=.18)
    quantities = [
        ('nominal_model_sensing_us_per_trial', 'Sensing exposure', '#1769a4'),
        ('backend_target_gate_estimate_us_per_trial', 'Gate delay', '#df7918'),
        ('backend_target_measurement_estimate_us_per_trial', 'Measurement delay', '#8a4bb0'),
    ]
    methods = ['QSP', 'ODMD', 'Direct Rabi']
    x = np.arange(3)
    for ax, k in zip(axes, (2, 3)):
        bottom = np.zeros(3)
        for field, label, color in quantities:
            values = [float(next(r for r in rows if int(r['K']) == k
                            and int(r['R']) == rounds and r['method'] == m)[field])
                      for m in methods]
            bars = ax.bar(x, values, bottom=bottom, width=.60, color=color,
                          edgecolor='white', linewidth=.8, label=label, zorder=3)
            assert np.allclose([b.get_height() for b in bars], values)
            AUDIT.append({'figure': stem, 'series': f'{label}, K={k}', 'values': values})
            bottom += values
        for pos, total in zip(x, bottom):
            ax.text(pos, total*1.13, f'{total:.1f}', ha='center', va='bottom', fontsize=20)
        ax.set_yscale('log')
        ax.set_ylim(10, upper)
        ax.set_xticks(x, ['APC-QSP', 'Qubit-JMLD', 'ABR'], fontsize=20)
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=4))
        ax.yaxis.set_major_formatter(LogFormatterMathtext())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.text(.04, .93, f'$K={k}$', transform=ax.transAxes, fontsize=20)
        ax.grid(axis='y', which='major', alpha=.18, linewidth=.6)
        ax.set_axisbelow(True)
    fig.supylabel('Total time (µs)', x=.025, y=.48, fontsize=24)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(.56, .995),
               ncol=3, frameon=False, fontsize=18, handlelength=1.4,
               columnspacing=1.1, handletextpad=.5)
    save(fig, stem)

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        'font.family': 'serif', 'font.serif': ['STIXGeneral'],
        'mathtext.fontset': 'stix', 'font.size': 20,
        'axes.labelsize': 24, 'xtick.labelsize': 20, 'ytick.labelsize': 20,
        'axes.linewidth': 1.25, 'pdf.fonttype': 42, 'ps.fonttype': 42,
    })
    pe = read_csv(SOURCE / 'ibm_na_odmd_redecode_qubit_jmld/results_three_receivers_subfloats/ibm_three_receivers_by_round.csv')
    for fmt in ('1x4', '1x8'):
        plot_pe(pe, fmt)
        project = 'ibm_qsp_odmd_rabi_1x4_d31_r10' if fmt == '1x4' else 'ibm_qsp_odmd_rabi_1x8_d31_r60_a05'
        run = SOURCE / project / 'runs/ibm_32'
        filename = 'ibm_posterior_vs_R.csv' if fmt == '1x4' else 'ibm_1x8_posterior_vs_R.csv'
        plot_posterior(read_csv(run / filename), fmt)
    timing = read_csv(SOURCE / 'ibm_qsp_odmd_rabi_1x8_d31_r60_a05/runs/ibm_32/ibm_timing_components_vs_R.csv')
    plot_timing(timing)
    timing_1x4 = read_csv(SOURCE / 'ibm_qsp_odmd_rabi_1x4_d31_r10/runs/ibm_32/ibm_timing_components_vs_R.csv')
    plot_timing(timing_1x4, '1x4')
    for path, digest in HASHES.items():
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest
    (OUT / 'plot_audit.json').write_text(json.dumps({
        'source_sha256': HASHES, 'sources_unchanged': True,
        'new_simulation': False, 'new_IBM_jobs': False,
        'fonts_pt': {'ticks': 20, 'axis_labels': 24, 'legends': '16.5–20'},
        'series': AUDIT,
    }, indent=2), encoding='utf-8')
    print(f'Created six hardware figures in {OUT}')

if __name__ == '__main__':
    main()
