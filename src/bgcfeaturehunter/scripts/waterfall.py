import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.ticker as ticker
import matplotlib.cm as cm
from matplotlib.lines import Line2D
import pyopenms as poms
import glob
import os

from bgcfeaturehunter.ms2 import visuals_mgf

def _sci_formatter(x, pos):
    if x == 0:
        return "0"
    if abs(x) >= 1000:
        exp   = int(np.floor(np.log10(abs(x))))
        coeff = x / 10**exp
        return fr"${coeff:.1f}\times10^{{{exp}}}$"
    return f"{x:g}"

SCI_FORMATTER = ticker.FuncFormatter(_sci_formatter)

GENOTYPE_COLORMAPS = {"WT": cm.Blues, "KO": cm.Reds, "OE": cm.Purples}
LINESTYLE_CYCLE    = ["solid", "dashed", "dotted", "dashdot"]
NO_MEDIA = "default"

def build_ordered_samples(classified_files, requested_media):
    plottable = [
        f for f in classified_files
        if f.get("group") not in (None, "blank")
    ]

    if requested_media:
        found = {f["media"] for f in plottable if f["media"] is not None}

        if not found:
            raise ValueError(
                f"None of the requested media {requested_media} were found "
                "in any filename. Check the --media substrings."
            )

        for m in requested_media:
            if m not in found:
                print(f"WARNING: medium '{m}' was requested but matched no files.")

        media_types = [m for m in requested_media if m in found]

        for f in plottable:
            if f["media"] is None:
                print(f"WARNING: {f['filename']} matched no requested medium and will not be plotted.")
        plottable = [f for f in plottable if f["media"] is not None]
    else:
        media_types = [NO_MEDIA]

    linestyles = {
        medium: LINESTYLE_CYCLE[i % len(LINESTYLE_CYCLE)]
        for i, medium in enumerate(media_types)
    }
    media_indices = {medium: i for i, medium in enumerate(media_types)}

    shade_values = np.linspace(0.40, 0.90, max(len(plottable), 1))

    samples = []
    for i, file_info in enumerate(plottable):
        gtype = file_info["group"]
        medium = file_info["media"] if requested_media else NO_MEDIA

        samples.append({
            **file_info,
            "genotype": gtype,
            "media": medium,
            "media_index": media_indices[medium],
            "color": GENOTYPE_COLORMAPS[gtype](shade_values[i]),
            "linestyle": linestyles[medium],
        })

    # Vertical positions, with a gap between genotype blocks
    y = 0.0
    current_genotype = None
    for sample in samples:
        if current_genotype is not None and sample["genotype"] != current_genotype:
            y += 2
        sample["y_pos"] = y
        y += 1.0
        current_genotype = sample["genotype"]

    return samples


def resolve_ms1_windows(presets, custom_ranges, ms1_config):
    if presets == []:
        presets = ms1_config["default_windows"]
    windows = [{"name": name, **ms1_config["presets"][name]} for name in presets or []]
    for low, high in custom_ranges:
        windows.append({"name": f"{low:+g} to {high:+g} Da", "mz_range": [low, high], **ms1_config["custom_range"]})
    return windows


class MS1Cache:
    def __init__(self, filepath):

        self.filepath  = filepath
        self.filename  = os.path.basename(filepath)
        self.rts = []
        self.mz_arrays = []
        self.int_arrays = []
        self.loaded = False

        try:
            exp = poms.OnDiscMSExperiment()
            exp.openFile(filepath)

            for i in range(exp.getNrSpectra()):
                spec = exp.getSpectrum(i)
                if spec.getMSLevel() == 1:
                    self.rts.append(spec.getRT())
                    mz, inten = spec.get_peaks()
                    self.mz_arrays.append(mz)
                    self.int_arrays.append(inten)

            self.rts    = np.array(self.rts)
            self.loaded = True

        except Exception as e:
            print(f"[Error] Could not load {self.filename}: {e}")

    def _scan_range(self, rt_min, rt_max):
        """Indices [start, end) of the MS1 scans with RT in [rt_min, rt_max)."""
        return np.searchsorted(self.rts, rt_min), np.searchsorted(self.rts, rt_max)

    def extract_trace(self, target_mz, ppm, rt_min, rt_max):
        """Extracted ion chromatogram: (rts, summed intensities within ppm of target_mz)."""
        if not self.loaded:
            return np.array([]), np.array([])

        idx_start, idx_end = self._scan_range(rt_min, rt_max)
        if idx_start >= idx_end:
            return np.array([]), np.array([])

        delta   = target_mz * ppm * 1e-6
        mz_low  = target_mz - delta
        mz_high = target_mz + delta

        xic_rt, xic_int = [], []
        for k in range(idx_start, idx_end):
            mzs = self.mz_arrays[k]
            ints = self.int_arrays[k]
            l = np.searchsorted(mzs, mz_low)
            r = np.searchsorted(mzs, mz_high)
            xic_rt.append(self.rts[k])
            xic_int.append(float(np.sum(ints[l:r])) if l < r else 0.0)

        return np.array(xic_rt), np.array(xic_int)

    def most_intense_scan(self, target_mz, ppm, rt_min, rt_max):
        """
        Among MS1 scans with RT in [rt_min, rt_max), find the one whose tallest
        peak within ppm of target_mz is highest.
        Returns (scan_index, peak_intensity), or (None, 0.0) if no scan has that m/z.
        scan_index indexes self.rts / self.mz_arrays / self.int_arrays.
        """
        if not self.loaded:
            return None, 0.0

        idx_start, idx_end = self._scan_range(rt_min, rt_max)
        delta = target_mz * ppm * 1e-6

        best_scan, best_intensity = None, 0.0
        for k in range(idx_start, idx_end):
            mzs = self.mz_arrays[k]
            l = np.searchsorted(mzs, target_mz - delta)
            r = np.searchsorted(mzs, target_mz + delta)
            if l < r:
                peak_intensity = float(self.int_arrays[k][l:r].max())
                if peak_intensity > best_intensity:
                    best_scan, best_intensity = k, peak_intensity
        return best_scan, best_intensity

    def nearest_scan(self, rt):
        return int(np.argmin(np.abs(self.rts - rt)))


class WaterfallPipeline:
    def __init__(self,arg_dic,classified_files):
        self.output_pdf = os.path.join(arg_dic["paths"]["out"], "waterfall.pdf")
        unique_csv = os.path.join(arg_dic["paths"]["out"], "unique_features.csv")
        if not os.path.exists(unique_csv):
            raise FileNotFoundError(f"Unique Feature CSV not found: {unique_csv}")

        self.df = pd.read_csv(unique_csv)


        if self.df.empty:
            raise ValueError("Feature CSV is empty.")

        all_files = sorted(glob.glob(os.path.join(arg_dic['paths']['mzml'], "*.mzML")))
        if not all_files:
            raise FileNotFoundError(f"No .mzML files found in {arg_dic['paths']['mzml']}")


        self.samples = build_ordered_samples(classified_files, arg_dic["media"])
        self.genotypes = list(dict.fromkeys(s["genotype"] for s in self.samples))
        self.linestyles = {s["media"]: s["linestyle"] for s in self.samples}

        if not self.samples:
            raise ValueError(
                "No mzML files could be classified. "
                "Check GENOTYPE_SUBSTRINGS and MEDIA_SUBSTRINGS."
            )

        self.caches = {}

    def _get_cache(self, filepath):
        if filepath not in self.caches:
            self.caches[filepath] = MS1Cache(filepath)
        return self.caches[filepath]


    def _legend_handles(self,arg_dic):
        handles = []

        handles.append(
            Line2D([0], [0], color='none', label='Genotype')
        )

        for geno in self.genotypes:
            show_name = arg_dic["display_names"][geno]
            handles.append(Line2D([0], [0], color=GENOTYPE_COLORMAPS[geno](0.70), lw=2.5, label=show_name))


        handles.append(
            Line2D([0], [0], color='none', label='Media')
        )

        for media, ls in self.linestyles.items():
            handles.append(Line2D([0], [0], color='dimgray', lw=2, linestyle=ls, label=media))


        return handles

    def _loaded_samples(self, genotype, medium=None):
        return [
            s for s in self.samples
            if s["genotype"] == genotype
            and (medium is None or s["media"] == medium)
            and self._get_cache(s["filepath"]).loaded
        ]

    def _most_intense(self, samples, target_mz, ppm, rt_min, rt_max):
        """Return (sample, scan_index) with the tallest peak at target_mz in the RT range, or None."""
        best, best_intensity = None, 0.0
        for s in samples:
            scan, peak_intensity = self._get_cache(s["filepath"]).most_intense_scan(target_mz, ppm, rt_min, rt_max)
            if scan is not None and peak_intensity > best_intensity:
                best, best_intensity = (s, scan), peak_intensity
        return best

    def _first_replicate_scan(self, samples, rt):
        if not samples:
            return None
        return samples[0], self._get_cache(samples[0]["filepath"]).nearest_scan(rt)

    def _mirror_scans(self, target_mz, target_rt, ppm, rt_min, rt_max, mirror_rt_window):
        """
        Choose the WT (top) and KO (bottom) MS1 scans, each as (sample, scan_index) or None.
        With a WT peak: the most intense WT scan, and the most intense KO scan in the same medium
        within mirror_rt_window of it (or the nearest scan of the first KO replicate if KO has no peak).
        Without: the first WT and KO replicates, at the feature RT, in the medium of the most intense KO sample.
        """
        wt = self._most_intense(self._loaded_samples("WT"), target_mz, ppm, rt_min, rt_max)
        if wt is not None:
            wt_sample, wt_scan = wt
            anchor_rt = self._get_cache(wt_sample["filepath"]).rts[wt_scan]
            ko_samples = self._loaded_samples("KO", wt_sample["media"])
            ko = self._most_intense(ko_samples, target_mz, ppm, anchor_rt - mirror_rt_window, anchor_rt + mirror_rt_window)
            return wt, ko or self._first_replicate_scan(ko_samples, anchor_rt)

        ko = self._most_intense(self._loaded_samples("KO"), target_mz, ppm, rt_min, rt_max)
        if ko is not None:
            medium = ko[0]["media"]
        else:
            medium = min(self.samples, key=lambda s: s["media_index"])["media"]
        return (
            self._first_replicate_scan(self._loaded_samples("WT", medium), target_rt),
            self._first_replicate_scan(self._loaded_samples("KO", medium), target_rt),
        )

    def _spectrum_half(self, chosen, display_name):
        if chosen is None:
            return {"mz": np.array([]), "intensity": np.array([]), "label": f"{display_name}   |   no sample"}
        sample, scan = chosen
        cache = self._get_cache(sample["filepath"])
        return {
            "mz": cache.mz_arrays[scan],
            "intensity": cache.int_arrays[scan],
            "label": f"{display_name}   |   {cache.filename}   |   RT {cache.rts[scan] / 60:.2f} min",
        }

    def _ms1_pages(self, pdf, target_mz, target_rt, rt_min, rt_max, ms1_windows, arg_dic, config):
        ppm = config["visual_inspection"]["ppm_error"]
        wt, ko = self._mirror_scans(
            target_mz, target_rt, ppm, rt_min, rt_max, config["ms1_spectrum"]["mirror_rt_window"]
        )
        top = self._spectrum_half(wt, arg_dic["display_names"]["WT"])
        bottom = self._spectrum_half(ko, arg_dic["display_names"]["KO"])
        feature_tolerance = target_mz * ppm * 1e-6
        difference_tolerance = 2 * target_mz * config["adduct_settings"]["adduct_ppm_diff"] * 1e-6

        for window in ms1_windows:
            title = (
                f"MS1   |   feature m/z {target_mz:.4f}   |   RT {target_rt / 60:.2f} min   |   "
                f"{window['name']} window"
            )
            visuals_mgf.plot_mirror_spectrum(
                pdf, top, bottom, target_mz, title, window,
                config["adducts"], feature_tolerance, difference_tolerance, config["ms1_spectrum"]["adduct_min_fraction"]
            )

    def run(self,arg_dic,config):
        ms1_windows = resolve_ms1_windows(arg_dic["mass_spectrum"], arg_dic["ms1_ranges"], config["ms1_spectrum"])

        ppm = config["visual_inspection"]["ppm_error"]

        print("Hold on, the waterfalls are coming!")
        features = [(float(rt), float(mz)) for rt, mz in self.df[['rt', 'mz']].itertuples(index=False, name=None)]
        total = len(features)
        print(f"Processing {total} feature(s)")

        with PdfPages(self.output_pdf) as pdf:
            for idx, (target_rt, target_mz) in enumerate(features, 1):
                if idx % 20 == 0:
                    print(f"[{idx:>{len(str(total))}}/{total}]")

                rt_min = max(0.0, target_rt - config["visual_inspection"]["RT_window"])
                rt_max = target_rt + config["visual_inspection"]["RT_window"]

                best = None

                fig = plt.figure(figsize=(12, 8))
                ax  = fig.add_subplot(111, projection='3d')

                for s in sorted(self.samples, key=lambda x: x['y_pos'], reverse=True):
                    cache = self._get_cache(s['filepath'])
                    if not cache.loaded:
                        continue

                    rt_raw, int_raw = cache.extract_trace(target_mz, ppm, rt_min, rt_max)

                    t_min_axis = rt_raw / 60.0

                    ax.plot(
                        t_min_axis,
                        np.full_like(t_min_axis, s['y_pos']),
                        int_raw,
                        color     = s['color'],
                        linestyle = s['linestyle'],
                        lw        = 1.8,
                        alpha     = 0.90,
                    )


                ax.view_init(elev=25, azim=-60)
                ax.zaxis.set_major_formatter(SCI_FORMATTER)

                ax.set_xlabel("Retention Time (min)", labelpad=10, fontweight='bold')
                ax.set_zlabel("Intensity", labelpad=15, fontweight='bold')
                ax.set_yticks([])

                try:
                    parent_id = self.df.loc[idx - 1, "adduct_parent_id"]

                    if pd.notna(parent_id) and str(parent_id).strip() != "":
                        adduct = self.df["adduct"].loc[idx - 1]
                        if adduct == "-H2O" or adduct =="-2xH2O":
                            ax.set_title(
                                f"m/z {target_mz:.4f}   |   RT {target_rt / 60:.2f} min \n Likely a waterloss. Check MS1 spectrum",
                                fontweight='bold', pad=20,
                            )
                        elif adduct == "+H2O" or adduct =="+2xH2O":
                            ax.set_title(
                                f"m/z {target_mz:.4f}   |   RT {target_rt / 60:.2f} min \n This product may have waterlosses. Check MS1 spectrum",
                                fontweight='bold', pad=20,
                            )
                        elif adduct == "+NH4":
                            ax.set_title(
                                f"m/z {target_mz:.4f}   |   RT {target_rt / 60:.2f} min \n This may be ammonium adduct. Check MS1 spectrum",
                                fontweight='bold', pad=20,
                            )
                        elif adduct == "-NH3":
                            ax.set_title(
                                f"m/z {target_mz:.4f}   |   RT {target_rt / 60:.2f} min \n THis may be an ammonium neutral loss. Check MS1 spectrum",
                                fontweight='bold', pad=20,
                            )
                        else:
                            ax.set_title(
                                f"m/z {target_mz:.4f}   |   RT {target_rt / 60:.2f} min \n likely {adduct} adduct",
                                fontweight='bold', pad=20,
                            )
                    else:
                        ax.set_title(
                        f"m/z {target_mz:.4f}   |   RT {target_rt / 60:.2f} min \n Did not find any neutral losses from the featurefile \n If any are shown in the MS1 spectrum, check retentiontime",
                        fontweight='bold', pad=20,
                    )
                except:
                        ax.set_title(
                        f"m/z {target_mz:.4f}   |   RT {target_rt / 60:.2f} min",
                        fontweight='bold', pad=20,
                    )

                ax.legend(
                    handles       = self._legend_handles(arg_dic),
                    loc           = 'center left',
                    bbox_to_anchor= (1.05, 0.5),
                    frameon       = False,
                    title         = "Condition",
                    title_fontsize= 10,
                )

                plt.tight_layout()
                pdf.savefig(fig, bbox_inches='tight')
                plt.close(fig)

                if ms1_windows:
                    self._ms1_pages(pdf, target_mz, target_rt, rt_min, rt_max, ms1_windows, arg_dic, config)

        print(f"Output saved to {self.output_pdf}")