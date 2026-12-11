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


def _parse_charge(value):
    return None if value is None else int(value.rstrip("+-"))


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
                    "charge": _parse_charge(params.get("CHARGE")),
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



def _mirror_mz_limits(top, bottom, feature_mz, mz_range):
    if mz_range is not None:
        return feature_mz + mz_range[0], feature_mz + mz_range[1]
    all_mz = np.concatenate([top["mz"], bottom["mz"], [feature_mz]])
    pad = 0.02 * (all_mz.max() - all_mz.min()) or 1.0
    return max(0.0, all_mz.min() - pad), all_mz.max() + pad


def _peaks_in_range(half, mz_low, mz_high):
    mz = np.asarray(half["mz"], dtype=float)
    intensity = np.asarray(half["intensity"], dtype=float)
    inside = (mz >= mz_low) & (mz <= mz_high)
    return mz[inside], intensity[inside]


ADDUCT_COLORS = [plt.cm.tab10(i) for i in range(10) if i not in (0, 3)]


def _adduct_peaks(mz, intensity, feature_peak_mz, known_differences, difference_tolerance, min_intensity):
    """
    Return (name, peak_index, color) for each known difference with a matching peak, taking the
    tallest match. Colors follow the order of known_differences, so each adduct keeps its color on every page.
    """
    adduct_peaks = []
    for position, (name, difference) in enumerate(known_differences.items()):
        is_match = (np.abs(mz - feature_peak_mz - difference) <= difference_tolerance) & (intensity >= min_intensity)
        matches = np.flatnonzero(is_match)
        if matches.size:
            color = ADDUCT_COLORS[position % len(ADDUCT_COLORS)]
            adduct_peaks.append((name, matches[np.argmax(intensity[matches])], color))
    return adduct_peaks


def plot_mirror_spectrum(pdf, top, bottom, feature_mz, title, window,
                         known_differences, feature_tolerance, difference_tolerance, adduct_min_fraction):

    PEAK_COLOR = "steelblue"
    TARGET_COLOR = "firebrick"

    mz_low, mz_high = _mirror_mz_limits(top, bottom, feature_mz, window["mz_range"])
    top_mz, top_intensity = _peaks_in_range(top, mz_low, mz_high)
    bottom_mz, bottom_intensity = _peaks_in_range(bottom, mz_low, mz_high)
    max_intensity = max(top_intensity.max(initial=0), bottom_intensity.max(initial=0)) or 1.0

    fig, ax = plt.subplots(figsize=(12, 7))
    for mz, intensity, direction in ((top_mz, top_intensity, 1), (bottom_mz, bottom_intensity, -1)):
        is_feature = np.abs(mz - feature_mz) <= feature_tolerance
        colors = np.where(is_feature, TARGET_COLOR, PEAK_COLOR)
        ax.vlines(mz, 0, direction * intensity, colors=colors, linewidth=1.0, alpha=0.85)
        ax.scatter(mz, direction * intensity, c=colors, s=4, zorder=3, alpha=0.85)


    is_top_feature = np.abs(top_mz - feature_mz) <= feature_tolerance
    label_threshold = window["label_threshold"] * top_intensity.max(initial=0)
    is_labeled = (top_intensity >= label_threshold) | is_top_feature

    if is_top_feature.any():
        feature_index = np.flatnonzero(is_top_feature)[np.argmax(top_intensity[is_top_feature])]
        feature_peak_mz = top_mz[feature_index]
        min_adduct_intensity = adduct_min_fraction * top_intensity[feature_index]
        for name, index, color in _adduct_peaks(top_mz, top_intensity, feature_peak_mz, known_differences, difference_tolerance, min_adduct_intensity):
            is_labeled[index] = True
            adduct_mz, adduct_intensity = top_mz[index], top_intensity[index]
            ax.vlines(adduct_mz, 0, adduct_intensity, color=color, linewidth=1.6, zorder=4)
            ax.scatter(adduct_mz, adduct_intensity, color=color, s=9, zorder=5)
            ax.plot([adduct_mz, feature_peak_mz], [adduct_intensity, adduct_intensity],
                    linestyle="--", color=color, linewidth=1.0, zorder=2)
            ax.text((adduct_mz + feature_peak_mz) / 2, adduct_intensity,
                    f"{abs(adduct_mz - feature_peak_mz):.4f}  {name}", ha="center", va="bottom",
                    fontsize=7, color=color, bbox=dict(facecolor="white", edgecolor="none", pad=1))

    is_bottom_feature = np.abs(bottom_mz - feature_mz) <= feature_tolerance
    if is_bottom_feature.any():
        bottom_feature_index = np.flatnonzero(is_bottom_feature)[np.argmax(bottom_intensity[is_bottom_feature])]
        min_bottom_adduct_intensity = adduct_min_fraction * bottom_intensity[bottom_feature_index]
        for name, index, color in _adduct_peaks(bottom_mz, bottom_intensity, bottom_mz[bottom_feature_index], known_differences, difference_tolerance, min_bottom_adduct_intensity):
            ax.vlines(bottom_mz[index], 0, -bottom_intensity[index], color=color, linewidth=1.6, zorder=4)
            ax.scatter(bottom_mz[index], -bottom_intensity[index], color=color, s=9, zorder=5)

    for peak_mz, peak_intensity, is_feature in zip(top_mz[is_labeled], top_intensity[is_labeled], is_top_feature[is_labeled]):
        ax.annotate(f"{peak_mz:.4f}", xy=(peak_mz, peak_intensity), xytext=(0, 6), textcoords="offset points",
                    ha="center", va="bottom", fontsize=7.5, rotation=30,
                    color=TARGET_COLOR if is_feature else "black",
                    fontweight="bold" if is_feature else "normal")

    ax.axhline(0, color="black", linewidth=0.8)
    ax.axvline(feature_mz, color="dimgray", linestyle=":", linewidth=0.9, alpha=0.6)
    ax.text(0.01, 0.98, top["label"], transform=ax.transAxes, va="top", fontsize=8, fontweight="bold")
    ax.text(0.01, 0.02, bottom["label"], transform=ax.transAxes, va="bottom", fontsize=8, fontweight="bold")

    ax.set_xlim(mz_low, mz_high)
    ax.set_ylim(-max_intensity * 1.35, max_intensity * 1.35)
    ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda y, pos: _sci_formatter(abs(y), pos)))
    ax.set_xlabel("m/z", fontweight="bold", fontsize=12)
    ax.set_ylabel("Intensity", fontweight="bold", fontsize=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title, fontsize=9, fontweight="bold", pad=12)

    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)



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


def main(arg_dic, mgf_name="MS2_consensus_spectra.mgf"):
    out_dir = arg_dic["paths"]["out"]
    mgf_path = os.path.join(out_dir, mgf_name)
    pdf_path = os.path.join(out_dir, os.path.splitext(mgf_name)[0] + ".pdf")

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