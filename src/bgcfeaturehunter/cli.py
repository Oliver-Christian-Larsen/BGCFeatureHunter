import argparse
import os
from importlib.resources import files
from importlib.metadata import version, PackageNotFoundError
import yaml
import json

import sys
import shlex
from datetime import datetime

def load_config():
    config = files("bgcfeaturehunter").joinpath("config.yaml").read_text()

    return yaml.safe_load(config)

def get_args(config):

    ms1_presets = list(config["ms1_spectrum"]["presets"])


    parser = argparse.ArgumentParser(description='Allow user to customize the workflow, for their needs',formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('--noise_threshold', type=float, default=10000.0, help="Noise threshold used in the preprocessing pipeline")

    parser.add_argument('--filter_ratio', type=float, default=0.8, help="Filtering ratio. Must be present in X/Y number of samples to be be retained during filtering")

    parser.add_argument('--media', type=str, nargs='+', help='One or more names of the media used. Use substrings, that are present in the mzML filename, eg. PDA.')
    
    parser.add_argument('--blank', type=str, help='The substring used to identify the samples from the blank if used. It will be subtracted, so both injection blanks and media backgrounds are accepted (currently does nothing)')
    
    parser.add_argument('--wt', type=str, default="WT", help='The substring used to identify the samples from the WT, or background')
    parser.add_argument('--ko', type=str, default="KO", help='The substring used to identify the samples from the deletion mutant')
    parser.add_argument('--oe', type=str, help='The substring used to identify the samples from an overexpression mutant')
    
    parser.add_argument('--wt-display', type=str, default="WT", help='The showname in the plot for WT')
    parser.add_argument('--ko-display', type=str, default="KO", help='The showname in the plot for KO')
    parser.add_argument('--oe-display', type=str, default="OE", help='The showname in the plot for OE')
    
    parser.add_argument('--mzml', type=str, default= "./data", help='The filepath to the calibrated centroided .mzML files')
    parser.add_argument('--out', type=str,  default= "./output", help='The output filepath')
    
    parser.add_argument('--no_pdf', action='store_true', help='Flag to disable the production of the waterfall pdf')
#    parser.add_argument('--adducts', action='store_true', help='Detect adducts. Only runs on the features in the unique features list')
    parser.add_argument('--fdr', action='store_true', help='Run the FDR permutation test after the pipeline (settings in config.yaml)')
    
    parser.add_argument('--mass_spectrum', nargs='*', metavar='PRESET', help=f'Add a WT/KO mirror MS1 spectrum after each waterfall, one page per preset ({", ".join(ms1_presets)}). Without a preset, ms1_spectrum.default_windows in config.yaml is used%(default).0s')
    parser.add_argument('--ms1_range', nargs=2, type=float, action='append', metavar=('LOW', 'HIGH'), help='Custom MS1 spectrum window in Da around the feature m/z, eg. --ms1_range -4 10. Can be repeated, and turns on the MS1 spectrum pages by itself')
    
    parser.add_argument('--elemental', action='store_true', help='If you want molecular formula calculation. By default, only runs if a feature has 1 > detected ions')
    parser.add_argument('--elemental_single', action='store_true', help='If you want molecular formula calculation for single ions. Only runs if --elemental is used')
    
    parser.add_argument('--elemental_feature_file', type=str, default=None, help='The feature file you want to calculate molecular formulas for. Defaults to <out>/unique_features.csv')


    parser.add_argument('--ms2_dir', type=str, default=None, help="path to the directory containing your MS2 targeted acquisition")
    parser.add_argument('--ms2_networking_diff', type=float, default=0.05, help="The mass error (Da) used when computing the molecular networks")

    parser.add_argument('--ms2_only', action='store_true', help='Skip the comparative analysis, and only do the targeted MS2 analysis')
    parser.add_argument('--ms2_binning_tolerance', type=float, default=0.05, help="Tolerance (Da) for two peaks to be binned within the same peak, for MS2 fragments")
    parser.add_argument('--ms2_binning_tolerance_rt', type=float, default=10.0, help="Time to have passed between two MS2 spectra of same precursor m/z / ce pair to make a new consensus group. Must be larger than the time between scans")
    parser.add_argument('--ms2_merge_files', action='store_true', help='Also merge the per-file MS2 consensus spectra across files into MS2_merged_consensus_spectra.mgf, with its own spectrum PDF and molecular network. THis may combine two isomers from within the same file!')
    parser.add_argument('--ms2_merge_ppm', type=float, default=15.0, help='Max precursor m/z difference (ppm) for consensus spectra from different files to be merged')
    parser.add_argument('--ms2_merge_rt_tolerance', type=float, default=30.0, help='Max RT difference (s) for consensus spectra from different files to be merged')
    parser.add_argument('--ms2_merge_min_cosine', type=float, default=0.8, help='Min cosine score to the most intense spectrum of the group for a spectrum to be merged')
    parser.add_argument('--ms2_merge_min_matched_peaks', type=int, default=6, help='Min number of matched peaks to the most intense spectrum of the group for a spectrum to be merged')

    args = parser.parse_args()
    bad = set(args.mass_spectrum or []) - set(ms1_presets)
    if bad:
        parser.error(f"Unknown --mass_spectrum preset(s): {', '.join(bad)}. Choose from {', '.join(ms1_presets)}")


    if args.elemental_feature_file is not None and not args.elemental:
        parser.error("--elemental_feature_file requires --elemental")
    
    if args.elemental_feature_file is None:
        args.elemental_feature_file = os.path.join(args.out, "unique_features.csv")

    if args.ms2_only and args.ms2_dir is None:
        parser.error("--ms2_only requires --ms2_dir")

    if args.ms2_merge_files and args.ms2_dir is None:
        parser.error("--ms2_merge_files requires --ms2_dir")

    os.makedirs(args.out, exist_ok=True)


    return args


def comparative_pipeline(args,config,arg_dic):
    
    print("Loading relevant libraies")
    from bgcfeaturehunter.scripts import classify_files
    from bgcfeaturehunter.scripts import preprocessing as pp
    from bgcfeaturehunter.scripts import filter_features
    from bgcfeaturehunter.scripts import unique
    from bgcfeaturehunter.scripts import waterfall
    from bgcfeaturehunter.scripts import PCA
    from bgcfeaturehunter.scripts import mass_deficit
    from bgcfeaturehunter.scripts import FDR
    from bgcfeaturehunter.scripts import adduct_detection

    
    print("Loaded libraries, running pipeline!")
    
    
    classified_files,mzml_files,conditions = classify_files.main(arg_dic)
    
    ref_file = pp.main(config,arg_dic,mzml_files)

    filter_features.main(config,arg_dic,classified_files,conditions)
    
    PCA.main(arg_dic,conditions)
    
    unique.main(config,arg_dic,classified_files)
    
    if args.fdr:
        FDR.main(config, arg_dic, conditions)
    
    mass_deficit.main(arg_dic)
#    if args.adducts:
#        adduct_detection.main(config,arg_dic)
    
    if args.elemental:
        from bgcfeaturehunter.elemental import calculate_MF
        from bgcfeaturehunter.elemental import get_relative_intensities
        ratio_data = get_relative_intensities.main(arg_dic)
        calculate_MF.main(ratio_data,arg_dic)
    
    if args.no_pdf == True:
        print("Job done! No visualization rendered")
    else:
        unique_csv = os.path.join(args.out, "unique_features.csv")
        with open(unique_csv) as fh:
            n_unique = sum(1 for _ in fh) - 1
        if n_unique == 0:
            print("No unique features found, so no waterfall PDF was made. "
                  "Consider lowering filter.present_ratio or setting "
                  "unique.allow_KO_detection: true in the config."
                  "Alternatively, lower the noise threshold.")
        else:
            pipe = waterfall.WaterfallPipeline(arg_dic, classified_files)
            pipe.run(arg_dic, config)

    return classified_files


def ms2_pipeline(args, arg_dic):
    from bgcfeaturehunter.ms2 import make_ms2_consensus
    from bgcfeaturehunter.ms2 import visuals_mgf
    from bgcfeaturehunter.ms2 import mln as molecular_network

    make_ms2_consensus.main(args.ms2_dir, arg_dic)
    visuals_mgf.main(arg_dic)
    molecular_network.main(arg_dic)

    if args.ms2_merge_files:
        from bgcfeaturehunter.ms2 import merge_across_files

        merge_across_files.main(arg_dic)
        visuals_mgf.main(arg_dic, mgf_name=merge_across_files.OUTPUT_MGF)
        molecular_network.main(arg_dic, mgf_name=merge_across_files.OUTPUT_MGF, output_prefix="merged_molecular_network")


def deep_merge(base, override):
    merged = dict(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged

def save_run_info(arg_dic,classified_files,final_config):

    log_dir = os.path.join(arg_dic["paths"]["out"],"logs")

    os.makedirs(log_dir, exist_ok=True)

    with open(os.path.join(log_dir, "CONFIG.json"), "w") as f:
        json.dump(final_config, f, indent=4) 

    try:
        pkg_version = version("bgcfeaturehunter")
    except PackageNotFoundError:
        pkg_version = "unknown"

    with open(os.path.join(log_dir, "run.log"), "w") as f:
        f.write(f"# {datetime.now().isoformat(timespec='seconds')}\n")
        f.write(f"# cwd: {os.getcwd()}\n")
        f.write(f"# python: {sys.executable}\n")
        f.write(f"# bgcfeaturehunter version: {pkg_version}\n")
        f.write(shlex.join(sys.argv) + "\n\n")
        f.write("#classified files:\n")
        for info in classified_files:
            f.write(f"{info['filename']} group={info['group']}  media={info['media']} \n")

    

def main():    
    config = load_config()
    args = get_args(config)
    

    arg_dic = {
        "strain" : {
            "KO" : args.ko, 
            "WT" : args.wt,
            "OE" : args.oe,
        },
        "preprocessing" : {
            "noise_threshold" : args.noise_threshold,
        },
        "display_names": {
            "KO": args.ko_display,
            "WT": args.wt_display,
            "OE": args.oe_display,
        },
        "media" : args.media or [],
        "blank": args.blank,
        "paths" : {
            "mzml" : args.mzml,
            "out" : args.out,
            "elemental_featurefile" : args.elemental_feature_file,
        },
        "ms2_binning_tolerance" : args.ms2_binning_tolerance,
        "ms2_binning_tolerance_rt" : args.ms2_binning_tolerance_rt,
        "ms2_merge_ppm" : args.ms2_merge_ppm,
        "ms2_merge_rt_tolerance" : args.ms2_merge_rt_tolerance,
        "ms2_merge_min_cosine" : args.ms2_merge_min_cosine,
        "ms2_merge_min_matched_peaks" : args.ms2_merge_min_matched_peaks,
        "elemental_single" : args.elemental_single,
        "filter_ratio" : args.filter_ratio,
        "mass_spectrum": args.mass_spectrum,
        "ms1_ranges": args.ms1_range or [],
        "networking_mass_diff" : args.ms2_networking_diff,

    }
    config["filter"]["present_ratio"] = args.filter_ratio
    final_config = deep_merge(config, arg_dic)
    classified_files = []

    if args.ms2_only:
        ms2_pipeline(args, arg_dic)

    elif args.ms2_dir is not None:
        classified_files = comparative_pipeline(args,config,arg_dic)
        ms2_pipeline(args, arg_dic)

    else:
        classified_files = comparative_pipeline(args,config,arg_dic)

    save_run_info(arg_dic,classified_files,final_config)




if __name__ == "__main__":
    main()
