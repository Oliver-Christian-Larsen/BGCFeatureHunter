import os

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages



def _sci_formatter(x, pos):
    if x == 0:
        return "0"
    if abs(x) >= 1e4:
        exponent = int(np.floor(np.log10(abs(x))))
        return fr"${x / 10**exponent:.1f}\times10^{{{exponent}}}$"
    return f"{x:g}"


def _parse_collision_energy(value):
    return None if value == "None" else float(value)


def read_mgf(mgf_path):
    """Read the spectra written by write_mgf_entry into a list of dicts."""
    spectra = []
    with open(mgf_path) as f:
        for line in f:
            line = line.strip()
            if line == "BEGIN IONS":
                params, peaks = {}, []
            elif line == "END IONS":
                mz, intensity = np.array(peaks, dtype=float).reshape(-1, 2).T
                spectra.append({
                    "title": params["TITLE"],
                    "precursor_mz": float(params["PEPMASS"].split()[0]),
                    "rt_seconds": float(params["RTINSECONDS"]),
                    "collision_energy": _parse_collision_energy(params["COLLISION_ENERGY"]),
                    "n_merged_scans": int(params["MERGED_SCANS"]),
                    "mz": mz,
                    "intensity": intensity,
                })
            elif "=" in line:
                key, value = line.split("=", 1)
                params[key] = value
            elif line:
                peaks.append(line.split()[:2])
    return spectra


def spectrum_title(spectrum):
    collision_energy = spectrum["collision_energy"]
    ce_label = f"CE {collision_energy:.1f} eV" if collision_energy is not None else "CE unknown"

    n_scans = spectrum["n_merged_scans"]
    scan_label = f"Consensus Spectrum of {n_scans} Scans" if n_scans > 1 else "Single Scan Spectrum"

    return (
        f"Precursor m/z {spectrum['precursor_mz']:.4f}   |   "
        f"RT {spectrum['rt_seconds'] / 60:.2f} min   |   "
        f"{ce_label}   |   {scan_label}"
    )

def most_intense_scan(retention_times, target_mz, mz_raw, rt_min, rt_max,intensities, best_scan, best_intensity):
    """
    Among MS1 scans with RT in [rt_min, rt_max], find the one whose tallest peak
    within PPM_TOLERANCE of target_mz is highest.
    Returns (scan_index, peak_intensity), or (None, 0.0) if no scan has that m/z.
    """
    PPM_TOLERANCE = 100
    mz_tolerance = target_mz * PPM_TOLERANCE * 1e-6
    first_scan = np.searchsorted(retention_times, rt_min, side="left")
    last_scan = np.searchsorted(retention_times, rt_max, side="right")
    print(first_scan,last_scan)
    print(intensities)

    for scan_index in range(first_scan, last_scan):
        left = np.searchsorted(mz_raw, target_mz - mz_tolerance)
        right = np.searchsorted(mz_raw, target_mz + mz_tolerance)
        print(mz_raw)
        print(left,right)
        if left < right:
            peak_intensity = float(intensities[left:right].max())
            if peak_intensity > best_intensity:
                best_scan, best_intensity = scan_index, peak_intensity
    return best_scan, best_intensity



def plot_spectrum(pdf, mz, intensity, precursor_mz, title,
                  max_intensity=None, xlim=None, highlight_ppm=None):

    PEAK_LABEL_THRESHOLD = 0.2
    PEAK_COLOR = "steelblue"
    TARGET_COLOR = "firebrick"

    mz = np.asarray(mz, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    if max_intensity is None:
        max_intensity = intensity.max() if intensity.size else 1.0
    if xlim is None:
        xlim = (0, precursor_mz * 1.05)

    if highlight_ppm is not None:
        tolerance = precursor_mz * highlight_ppm * 1e-6
        is_target = np.abs(mz - precursor_mz) <= tolerance
    else:
        is_target = np.zeros(mz.shape, dtype=bool)

    fig, ax = plt.subplots(figsize=(12, 5))
    ax.vlines(mz, 0, intensity, color=PEAK_COLOR, linewidth=1.0, alpha=0.85)
    ax.plot(mz, intensity, "o", color=PEAK_COLOR, markersize=2.0, zorder=3, alpha=0.85)
    if is_target.any():
        ax.vlines(mz[is_target], 0, intensity[is_target], color=TARGET_COLOR, linewidth=1.6, zorder=4)
        ax.plot(mz[is_target], intensity[is_target], "o", color=TARGET_COLOR, markersize=3.0, zorder=5)
    ax.axvline(precursor_mz, color="dimgray", linestyle=":", linewidth=0.9, alpha=0.6)

    is_labeled = (intensity >= PEAK_LABEL_THRESHOLD * max_intensity) | is_target
    for peak_mz, peak_intensity, target in zip(mz[is_labeled], intensity[is_labeled], is_target[is_labeled]):
        ax.annotate(
            f"{peak_mz:.4f}",
            xy=(peak_mz, peak_intensity),
            xytext=(0, 6),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=7.5,
            rotation=30,
            color=TARGET_COLOR if target else "black",
            fontweight="bold" if target else "normal",
        )

    ax.set_xlim(*xlim)
    ax.set_ylim(0, max_intensity * 1.30)
    ax.xaxis.set_major_formatter(ticker.FormatStrFormatter("%.0f"))
    ax.yaxis.set_major_formatter(ticker.FuncFormatter(_sci_formatter))
    ax.set_xlabel("m/z", fontweight="bold", fontsize=12)
    ax.set_ylabel("Intensity", fontweight="bold", fontsize=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title, fontsize=9, fontweight="bold", pad=12)

    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)



def main(arg_dic):
    out_dir = arg_dic["paths"]["out"]
    mgf_path = os.path.join(out_dir, "MS2_consensus_spectra.mgf")
    pdf_path = os.path.join(out_dir, "MS2_consensus_spectra.pdf")

    spectra = read_mgf(mgf_path)
    print(f"Read {len(spectra)} spectra from {mgf_path}")

    with PdfPages(pdf_path) as pdf:
        for spectrum in spectra:
            print(f"  {spectrum['title']}  m/z {spectrum['precursor_mz']:.4f}  {len(spectrum['mz'])} peaks")
            plot_spectrum(
                pdf,
                spectrum["mz"],
                spectrum["intensity"],
                spectrum["precursor_mz"],
                spectrum_title(spectrum),
            )

    print(f"Done. {len(spectra)} pages written -> {pdf_path}")


if __name__ == "__main__":
    main(arg_dic)