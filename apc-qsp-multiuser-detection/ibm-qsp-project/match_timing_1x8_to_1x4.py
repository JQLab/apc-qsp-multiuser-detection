"""Export the 1x8 timing figure using the enlarged 1x4 typography/layout."""
import hashlib
import importlib.util
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('paper_figures', HERE / 'plot_hardware_figures.py')
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

def save_matched(fig, stem):
    target = base.OUT / 'ibm_1x8_timing_components_bar_matched_1x4.pdf'
    # Identical dimensions and fixed margins avoid unequal manuscript scaling.
    assert tuple(fig.get_size_inches()) == (10.2, 4.8)
    assert fig._supylabel.get_fontsize() == 24
    for ax in fig.axes:
        assert all(label.get_fontsize() == 20 for label in ax.get_xticklabels())
        assert all(spine.get_linewidth() == 1.4 for spine in ax.spines.values())
    fig.savefig(target)
    fig.savefig(target.with_suffix('.png'), dpi=220)
    plt.close(fig)
    print(target)

def main():
    plt.rcParams.update({
        'font.family': 'serif', 'font.serif': ['STIXGeneral'],
        'mathtext.fontset': 'stix', 'font.size': 20,
        'axes.labelsize': 24, 'xtick.labelsize': 20, 'ytick.labelsize': 20,
        'axes.linewidth': 1.4, 'pdf.fonttype': 42, 'ps.fonttype': 42,
    })
    base.OUT.mkdir(parents=True, exist_ok=True)
    base.save = save_matched
    source = base.SOURCE / 'ibm_qsp_odmd_rabi_1x8_d31_r60_a05/runs/ibm_32/ibm_timing_components_vs_R.csv'
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    base.plot_timing(base.read_csv(source), '1x8')
    assert hashlib.sha256(source.read_bytes()).hexdigest() == digest

if __name__ == '__main__':
    main()
