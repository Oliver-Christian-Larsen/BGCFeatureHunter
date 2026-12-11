import pyopenms as oms
from collections import defaultdict
import numpy as np
import glob as glob
import os
from pathlib import Path



def get_ce(scan):
    p = scan.getPrecursors()[0]
    ce = p.getMetaValue("collision energy")
    if ce and ce > 0:
        return round(float(ce), 1)
    return None


def group_by_precursor_and_rt(scans, rt_gap_s):
    by_precursor = defaultdict(list)
    for scan in sorted(scans, key=lambda scan: scan.getRT()):
        by_precursor[round(scan.getPrecursors()[0].getMZ(), 2)].append(scan)

    groups = []
    for precursor_scans in by_precursor.values():
        groups.append([precursor_scans[0]])
        for previous_scan, scan in zip(precursor_scans, precursor_scans[1:]):
            if scan.getRT() - previous_scan.getRT() > rt_gap_s:
                groups.append([])
            groups[-1].append(scan)
    return groups



def get_and_merge_spectrum(mzml, filename_no_ext, rt_gap_s):
    exp = oms.MSExperiment()
    oms.MzMLFile().load(mzml, exp)

    by_ce = defaultdict(list)
    for s in exp:
        if s.getMSLevel() == 2 and s.getPrecursors():
            by_ce[get_ce(s)].append(s)

    if None in by_ce:
        print(f"WARNING: {len(by_ce[None])} MS2 scans in {filename_no_ext} have no collision energy; "
              "they are grouped together regardless of CE.")

    merged = []
    for ce, scans in by_ce.items():
        groups = group_by_precursor_and_rt(scans, rt_gap_s)
        print(f"CE {ce}: {len(scans)} scans -> {len(groups)} groups")
        for member_scans in groups:
            apex_scan = max(member_scans, key=lambda scan: scan.get_peaks()[1].sum())
            merged.append((ce, len(scans), apex_scan, member_scans, filename_no_ext))

    return merged


def collapse_peaks(mz, intensity, tolerance_da):
    mz = np.asarray(mz, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    nonzero = intensity > 0
    mz, intensity = mz[nonzero], intensity[nonzero]

    assigned = np.zeros(len(mz), dtype=bool)
    collapsed_mz, collapsed_intensity = [], []

    for anchor in np.argsort(intensity)[::-1]:
        if assigned[anchor]:
            continue
        in_window = ~assigned & (np.abs(mz - mz[anchor]) <= tolerance_da)
        window_intensity = intensity[in_window]
        collapsed_mz.append(np.average(mz[in_window], weights=window_intensity))
        collapsed_intensity.append(window_intensity.sum())
        assigned |= in_window

    collapsed_mz = np.array(collapsed_mz)
    collapsed_intensity = np.array(collapsed_intensity)
    by_mz = np.argsort(collapsed_mz)
    return collapsed_mz[by_mz], collapsed_intensity[by_mz]


def filter_low_intensities(mz, intensity, precursor_mz, relative_cutoff=0.02):
    _, fragment_intensity = remove_above_precursor(mz, intensity, precursor_mz, above_precursor=-0.5)
    if len(fragment_intensity) == 0:
        return mz, intensity
    above_cutoff = intensity > relative_cutoff * fragment_intensity.max()
    return mz[above_cutoff], intensity[above_cutoff]


def remove_above_precursor(mz, intensity, precursor_mz, above_precursor):
    below = mz < precursor_mz + above_precursor
    return mz[below], intensity[below]


def peaks_present_in_scan(consensus_mz, scan_mz, tolerance_da):
    right = np.clip(np.searchsorted(scan_mz, consensus_mz), 1, len(scan_mz) - 1)
    nearest_distance = np.minimum(
        np.abs(scan_mz[right - 1] - consensus_mz),
        np.abs(scan_mz[right] - consensus_mz),
    )
    return nearest_distance <= tolerance_da


def select_eluting_scans(apex_scan, member_scans, tolerance_da, precursor_mz, min_signal_fraction=0.05, n_top_peaks=5):
    """Trace the summed intensity of the apex scan's n_top_peaks most intense peaks across the
    member scans, and return the scans where it reaches min_signal_fraction of its maximum."""
    apex_mz, apex_intensity = apex_scan.get_peaks()
    apex_mz, apex_intensity = remove_above_precursor(apex_mz, apex_intensity, precursor_mz, above_precursor= -0.5 )
    top_mz = apex_mz[np.argsort(apex_intensity)[::-1][:n_top_peaks]]

    top_peak_signal = []
    for scan in member_scans:
        mz, intensity = scan.get_peaks()
        near_top_peak = (np.abs(mz[:, None] - top_mz[None, :]) <= tolerance_da).any(axis=1)
        top_peak_signal.append(intensity[near_top_peak].sum())

    top_peak_signal = np.array(top_peak_signal)
    eluting = top_peak_signal >= min_signal_fraction * top_peak_signal.max()
    return [scan for scan, is_eluting in zip(member_scans, eluting) if is_eluting]


def filter_reproducible_peaks(mz, intensity, member_scans, tolerance_da, min_scan_fraction):

    member_mz_arrays = [np.sort(scan.get_peaks()[0]) for scan in member_scans]
    usable_mz_arrays = [scan_mz for scan_mz in member_mz_arrays if len(scan_mz) >= 2]
    if not usable_mz_arrays:
        return mz, intensity

    counts = sum(peaks_present_in_scan(mz, scan_mz, tolerance_da) for scan_mz in usable_mz_arrays)
    reproducible = counts / len(member_scans) >= min_scan_fraction
    return mz[reproducible], intensity[reproducible]


def write_mgf_entry(f, mz, inten, precursor_mz, precursor_charge, rt_seconds, title, n_scans_merged, n_scans_in_block, collision_energy, extra_fields=None):
    f.write("BEGIN IONS\n")
    f.write(f"TITLE={title}\n")
    f.write(f"PEPMASS={precursor_mz:.6f}\n")
    if precursor_charge:
        f.write(f"CHARGE={abs(int(precursor_charge))}+\n")
    f.write(f"RTINSECONDS={int(round(rt_seconds,0))}\n")
    f.write(f"MERGED_SCANS={n_scans_merged}\n")
    f.write(f"COLLISION_ENERGY={collision_energy}\n")
    for key, value in (extra_fields or {}).items():
        f.write(f"{key}={value}\n")
    order = np.argsort(mz)
    for m, i in zip(mz[order], inten[order]):
        f.write(f"{m:.5f} {i:.1f}\n")
    f.write("END IONS\n\n")


def write_mgf(ms2_blocks, out_path, tolerance_da, min_scan_fraction=0.2):
    with open(out_path, "a") as f:
        for index, (ce, n_scans_in_block, apex_scan, member_scans, filename_no_ext) in enumerate(ms2_blocks, start=1):
            precursor = apex_scan.getPrecursors()[0]
            mz = np.concatenate([scan.get_peaks()[0] for scan in member_scans])
            intensity = np.concatenate([scan.get_peaks()[1] for scan in member_scans])
            mz, intensity = collapse_peaks(mz, intensity, tolerance_da)
            eluting_scans = select_eluting_scans(apex_scan, member_scans, tolerance_da, precursor.getMZ(), min_signal_fraction=0.05, n_top_peaks=5)
            mz, intensity = filter_reproducible_peaks(mz, intensity, eluting_scans, tolerance_da, min_scan_fraction)
            mz, intensity = remove_above_precursor(mz, intensity, precursor.getMZ(), above_precursor=2)
            mz, intensity = filter_low_intensities(mz, intensity,precursor.getMZ())
            if len(mz) == 0:
                continue

            write_mgf_entry(
                f, mz, intensity,
                precursor_mz=precursor.getMZ(),
                precursor_charge=precursor.getCharge(),
                rt_seconds=apex_scan.getRT(),
                title=f"{filename_no_ext}_consensusspectrum_{index}",
                n_scans_merged=len(member_scans),
                n_scans_in_block=n_scans_in_block,
                collision_energy=ce,
            )

def main(ms2_filepath,arg_dic):
    os.makedirs(arg_dic["paths"]["out"], exist_ok=True)

    tolerance_da = arg_dic["ms2_binning_tolerance"]
    rt_gap_s = arg_dic["ms2_binning_tolerance_rt"]

    ms2_mzml = glob.glob(os.path.join(ms2_filepath, "*mzML"))

    if len(ms2_mzml) == 0:
        raise FileNotFoundError(f"No mzML files are found within the '{ms2_filepath}' path")

    out_mgf_file = os.path.join(arg_dic["paths"]["out"],"MS2_consensus_spectra.mgf")

    open(out_mgf_file, "w").close()

    for file in ms2_mzml:

        filename_no_ext = Path(file).stem

        ms2_blocks = get_and_merge_spectrum(file,filename_no_ext,rt_gap_s)

        write_mgf(ms2_blocks, out_mgf_file, tolerance_da=tolerance_da)

if __name__ == "__main__":
    main(ms2_filepath,arg_dic)