"""
Merge the cleaned per-file MS2 consensus spectra across files.

Reads MS2_consensus_spectra.mgf and merges spectra in two gates:
  1. same collision energy, precursor within ppm and RT within rt_tolerance_s
  2. cosine score >= min_cosine with at least min_matched_peaks matched peaks,
     compared against the most intense spectrum of the group
Intensities are kept as they are, so the more intense spectra weigh more in the merged
peak positions and intensities. Merging uses the same peak collapsing and low-intensity
filter as within a file.
"""
import os

import numpy as np
from matchms import Spectrum
from matchms.similarity import CosineGreedy

from bgcfeaturehunter.ms2.make_ms2_consensus import collapse_peaks, filter_low_intensities, write_mgf_entry
from bgcfeaturehunter.ms2.visuals_mgf import read_mgf


INPUT_MGF = "MS2_consensus_spectra.mgf"
OUTPUT_MGF = "MS2_merged_consensus_spectra.mgf"
TITLE_SEPARATOR = "_consensusspectrum_"


def source_file(spectrum):
    """Titles are written as <file>_consensusspectrum_<n> by make_ms2_consensus."""
    return spectrum["title"].rsplit(TITLE_SEPARATOR, 1)[0]


def total_intensity(spectrum):
    return spectrum["intensity"].sum()


def group_by_precursor(spectra, ppm, rt_tolerance_s):
    """
    Gate 1. Each spectrum joins the first group whose first spectrum has the same collision energy,
    a precursor within ppm and an RT within rt_tolerance_s; otherwise it starts a new group.
    Spectra are visited in m/z order, so the search can stop at groups that are too far below.
    """
    groups = []
    for spectrum in sorted(spectra, key=lambda s: s["precursor_mz"]):
        for group in reversed(groups):
            reference = group[0]
            mz_tolerance = reference["precursor_mz"] * ppm * 1e-6
            if spectrum["precursor_mz"] - reference["precursor_mz"] > mz_tolerance:
                groups.append([spectrum])
                break
            if (spectrum["collision_energy"] == reference["collision_energy"]
                    and abs(spectrum["rt_seconds"] - reference["rt_seconds"]) <= rt_tolerance_s):
                group.append(spectrum)
                break
        else:
            groups.append([spectrum])
    return groups


def as_matchms(spectrum):
    order = np.argsort(spectrum["mz"])
    return Spectrum(
        mz=spectrum["mz"][order].astype(float),
        intensities=spectrum["intensity"][order].astype(float),
        metadata={"precursor_mz": spectrum["precursor_mz"]},
    )


def split_by_similarity(candidates, similarity, min_cosine, min_matched_peaks):
    """
    Gate 2. The most intense remaining spectrum seeds a group, and every other remaining spectrum
    with cosine >= min_cosine and >= min_matched_peaks matched peaks to that seed joins it.
    Repeat until all spectra are placed. The seed is always first in its group.
    """
    remaining = sorted(candidates, key=total_intensity, reverse=True)
    groups = []
    while remaining:
        seed, rest = remaining[0], remaining[1:]
        seed_spectrum = as_matchms(seed)
        group, remaining = [seed], []
        for spectrum in rest:
            result = similarity.pair(seed_spectrum, as_matchms(spectrum))
            if result["score"] >= min_cosine and result["matches"] >= min_matched_peaks:
                group.append(spectrum)
            else:
                remaining.append(spectrum)
        groups.append(group)
    return groups


def merge_group(group, tolerance_da):
    """Merge with raw intensities; precursor m/z comes from the seed (most intense spectrum)."""
    precursor_mz = group[0]["precursor_mz"]
    mz = np.concatenate([s["mz"] for s in group])
    intensity = np.concatenate([s["intensity"] for s in group])
    mz, intensity = collapse_peaks(mz, intensity, tolerance_da)
    return filter_low_intensities(mz, intensity, precursor_mz)


def main(arg_dic):
    out_dir = arg_dic["paths"]["out"]
    input_path = os.path.join(out_dir, INPUT_MGF)
    output_path = os.path.join(out_dir, OUTPUT_MGF)
    tolerance_da = arg_dic["ms2_binning_tolerance"]

    spectra = [s for s in read_mgf(input_path) if len(s["mz"]) > 0]
    similarity = CosineGreedy(tolerance=tolerance_da)

    groups = []
    for candidates in group_by_precursor(spectra, arg_dic["ms2_merge_ppm"], arg_dic["ms2_merge_rt_tolerance"]):
        groups.extend(split_by_similarity(
            candidates, similarity, arg_dic["ms2_merge_min_cosine"], arg_dic["ms2_merge_min_matched_peaks"]
        ))
    groups.sort(key=lambda g: (g[0]["precursor_mz"], g[0]["rt_seconds"]))

    written = 0
    with open(output_path, "w") as f:
        for group in groups:
            seed = group[0]
            mz, intensity = merge_group(group, tolerance_da)
            if len(mz) == 0:
                continue
            written += 1
            write_mgf_entry(
                f, mz, intensity,
                precursor_mz=seed["precursor_mz"],
                precursor_charge=seed["charge"],
                rt_seconds=seed["rt_seconds"],
                title=f"merged_consensusspectrum_{written}",
                n_scans_merged=sum(s["n_merged_scans"] for s in group),
                n_scans_in_block=len(group),
                collision_energy=seed["collision_energy"],
                extra_fields={
                    "MERGED_SPECTRA": len(group),
                    "SEED_SPECTRUM": seed["title"],
                    "SOURCE_FILES": ";".join(sorted({source_file(s) for s in group})),
                },
            )

    n_merged = sum(1 for g in groups if len(g) > 1)
    print(f"Merged {len(spectra)} consensus spectra into {written} spectra "
          f"({n_merged} built from more than one spectrum) -> {output_path}")
