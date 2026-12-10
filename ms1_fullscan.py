import glob
import os

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
import pyopenms as poms
from matplotlib.backends.backend_pdf import PdfPages


PPM_TOLERANCE = 10.0
RT_BUFFER_SEC = 30.0
MZ_WINDOW_LEFT = 115
MZ_WINDOW_RIGHT = 30
LABEL_FRACTION_OF_MAX = 0.12


def load_ms1_scans(filepath):
    """Return (retention_times, spectra) for every MS1 scan; spectra holds (mz_array, intensity_array) pairs."""
    experiment = poms.OnDiscMSExperiment()
    if not experiment.openFile(filepath):
        raise IOError(f"Could not open {filepath}")

    retention_times, spectra = [], []
    for i in range(experiment.getNrSpectra()):
        spectrum = experiment.getSpectrum(i)
        if spectrum.getMSLevel() == 1:
            retention_times.append(spectrum.getRT())
            spectra.append(spectrum.get_peaks())
    return np.array(retention_times), spectra


def most_intense_scan(retention_times, spectra, target_mz, rt_min, rt_max):
    """
    Among MS1 scans with RT in [rt_min, rt_max], find the one whose tallest peak
    within PPM_TOLERANCE of target_mz is highest.
    Returns (scan_index, peak_intensity), or (None, 0.0) if no scan has that m/z.
    """
    mz_tolerance = target_mz * PPM_TOLERANCE * 1e-6
    first_scan = np.searchsorted(retention_times, rt_min, side="left")
    last_scan = np.searchsorted(retention_times, rt_max, side="right")

    best_scan, best_intensity = None, 0.0
    for scan_index in range(first_scan, last_scan):
        mzs, intensities = spectra[scan_index]
        left = np.searchsorted(mzs, target_mz - mz_tolerance)
        right = np.searchsorted(mzs, target_mz + mz_tolerance)
        if left < right:
            peak_intensity = float(intensities[left:right].max())
            if peak_intensity > best_intensity:
                best_scan, best_intensity = scan_index, peak_intensity
    return best_scan, best_intensity


def _sci_formatter(x, pos):
    if x == 0:
        return "0"
    if abs(x) >= 1e4:
        exponent = int(np.floor(np.log10(abs(x))))
        coefficient = x / 10**exponent
        return fr"${coefficient:.1f}\times10^{{{exponent}}}$"
    return f"{x:g}"


SCI_FORMATTER = ticker.FuncFormatter(_sci_formatter)


def plot_spectrum(pdf, mzs, intensities, mz_low, mz_high, title):
    """Draw a stick spectrum on one PDF page, labelling peaks above LABEL_FRACTION_OF_MAX of the tallest."""
    max_intensity = float(np.max(intensities))
    label_threshold = LABEL_FRACTION_OF_MAX * max_intensity

    fig, ax = plt.subplots(figsize=(12, 5))
    ax.vlines(mzs, 0, intensities, color="steelblue", linewidth=1.2)
    ax.plot(mzs, intensities, "o", color="steelblue", markersize=2.5, zorder=3)

    ax.set_xlim(mz_low, mz_high)
    ax.set_ylim(0, max_intensity * 1.25)
    ax.xaxis.set_major_locator(ticker.MultipleLocator(1.0))
    ax.xaxis.set_minor_locator(ticker.MultipleLocator(0.5))
    ax.yaxis.set_major_formatter(SCI_FORMATTER)
    ax.set_xlabel("m/z", fontweight="bold", fontsize=12)
    ax.set_ylabel("Intensity", fontweight="bold", fontsize=12)

    for mz_value, intensity in zip(mzs, intensities):
        if intensity >= label_threshold:
            ax.annotate(
                f"{mz_value:.4f}",
                xy=(mz_value, intensity),
                xytext=(0, 6),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7.5,
                rotation=30,
            )

    ax.set_title(title, fontsize=10, fontweight="bold", pad=12)
    ax.tick_params(axis="x", labelsize=8, rotation=30)
    ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def main(arg_dic):
    OUTPUT_PDF = os.path.join(arg_dic["paths"]["out"],"isotope_pattenrs.pdf")

    features = pd.read_csv(os.path.join(arg_dic["paths"]["out"],"unique_features.csv"))

    mzml_files = sorted(glob.glob(os.path.join(arg_dic["paths"]["mzml"], "*.mzML")))
    if not mzml_files:
        raise FileNotFoundError(f"No .mzML files found in {arg_dic["paths"]["mzml"]}")

    scans_by_file = {}
    for filepath in mzml_files:
        print(f"  Loading: {os.path.basename(filepath)}")
        scans_by_file[filepath] = load_ms1_scans(filepath)

    total = len(features)
    print(f"\nProcessing {total} feature(s)…")

    with PdfPages(OUTPUT_PDF) as pdf:
        for number, (target_rt, target_mz) in enumerate(features[["rt", "mz"]].itertuples(index=False), 1):
            print(f"  [{number:>{len(str(total))}}/{total}]  mz={target_mz:.4f}  rt={target_rt:.1f} s")

            rt_min = max(0.0, target_rt - RT_BUFFER_SEC)
            rt_max = target_rt + RT_BUFFER_SEC

            best_file, best_scan, best_intensity = None, None, 0.0
            for filepath, (retention_times, spectra) in scans_by_file.items():
                scan_index, peak_intensity = most_intense_scan(
                    retention_times, spectra, target_mz, rt_min, rt_max
                )
                if peak_intensity > best_intensity:
                    best_file, best_scan, best_intensity = filepath, scan_index, peak_intensity

            if best_scan is None:
                print("    [Skip] No signal found for this feature.")
                continue

            retention_times, spectra = scans_by_file[best_file]
            mzs, intensities = spectra[best_scan]
            mz_low = target_mz - MZ_WINDOW_LEFT
            mz_high = target_mz + MZ_WINDOW_RIGHT
            left = np.searchsorted(mzs, mz_low)
            right = np.searchsorted(mzs, mz_high)

            title = f"m/z {target_mz:.4f}   |   RT {retention_times[best_scan] / 60:.2f} min"
            plot_spectrum(pdf, mzs[left:right], intensities[left:right], mz_low, mz_high, title)

    print(f"\nDone.  Output saved → {OUTPUT_PDF}")


if __name__ == "__main__":
    main(arg_dic)