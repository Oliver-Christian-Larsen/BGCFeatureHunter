import pyopenms as oms
from collections import defaultdict
import numpy as np


def make_merger():
    merger = oms.SpectraMerger()
    param = merger.getParameters()
    param.setValue("precursor_method:mz_tolerance", 0.1)  
    param.setValue("precursor_method:rt_tolerance", 10.0)
    param.setValue("mz_binning_width_unit", "Da")
    param.setValue("mz_binning_width", 0.05)
    merger.setParameters(param)
    print(merger.getParameters())

    return merger

def get_ce(scan):
    p = scan.getPrecursors()[0]
    ce = p.getMetaValue("collision energy")
    if ce and ce > 0:
        return round(float(ce), 1)
    return None


def get_and_merge_spectrum(merger, mzml):
    exp = oms.MSExperiment()
    oms.MzMLFile().load(mzml, exp)

    by_ce = defaultdict(list)
    for s in exp:
        if s.getMSLevel() == 2 and s.getPrecursors():
            by_ce[get_ce(s)].append(s)

    merged = []
    for ce, scans in by_ce.items():
        sub = oms.MSExperiment()
        for s in scans:
            sub.addSpectrum(s)
        sub.sortSpectra(True)

        n_before = sub.size()
        merger.mergeSpectraPrecursors(sub)
        out = [s for s in sub if s.getMSLevel() == 2]

        print(f"CE {ce}: {n_before} scans -> {len(out)} merged")
        merged.extend((ce, n_before, s) for s in out)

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
    _, fragment_intensity = keep_below_precursor(mz, intensity, precursor_mz, above_precursor=-0.5)
    if len(fragment_intensity) == 0:
        return mz, intensity
    above_cutoff = intensity > relative_cutoff * fragment_intensity.max()
    return mz[above_cutoff], intensity[above_cutoff]

def keep_below_precursor(mz, intensity, precursor_mz, above_precursor):
    below = mz < precursor_mz + above_precursor
    return mz[below], intensity[below]


def write_mgf_entry(f, mz, inten, precursor_mz, precursor_charge, rt_seconds, title, n_scans_merged, n_scans_in_block, collision_energy):
    f.write("BEGIN IONS\n")
    f.write(f"TITLE={title}\n")
    f.write(f"PEPMASS={precursor_mz:.6f}\n")
    if precursor_charge:
        f.write(f"CHARGE={abs(int(precursor_charge))}+\n")
    f.write(f"RTINSECONDS={rt_seconds:.4f}\n")
    f.write(f"MERGED_SCANS={n_scans_merged}/{n_scans_in_block}\n")
    f.write(f"COLLISION_ENERGY={collision_energy}\n")
    order = np.argsort(mz)
    for m, i in zip(mz[order], inten[order]):
        f.write(f"{m:.5f} {i:.1f}\n")
    f.write("END IONS\n\n")


def write_mgf(ms2_blocks, out_path, source_name, tolerance_da):
    with open(out_path, "w") as f:
        for index, (ce, n_scans_in_block, spectrum) in enumerate(ms2_blocks, start=1):
            precursor = spectrum.getPrecursors()[0]
            mz, intensity = spectrum.get_peaks()
            mz, intensity = collapse_peaks(mz, intensity, tolerance_da)
            mz, intensity = keep_below_precursor(mz, intensity, precursor.getMZ(), above_precursor=2)
            mz, intensity = filter_low_intensities(mz, intensity,precursor.getMZ())
            if len(mz) == 0:
                continue

            write_mgf_entry(
                f, mz, intensity,
                precursor_mz=precursor.getMZ(),
                precursor_charge=precursor.getCharge(),
                rt_seconds=spectrum.getRT(),
                title=f"{source_name}_{index}_CE{ce}",
                n_scans_merged=len(spectrum.getNativeID().split(",")),
                n_scans_in_block=n_scans_in_block,
                collision_energy=ce,
            )

def main():
    mzml = "/home/user/KW_TES_OCL_ox_01_ms2p_111_01_18621_calibrated_centroided.mzML"

    merger = make_merger()

    ms2_blocks = get_and_merge_spectrum(merger,mzml)

    write_mgf(ms2_blocks, out_path="./output/test.mgf", source_name="test", tolerance_da=0.05)


main()