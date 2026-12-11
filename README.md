# BGCFeatureHunter

A simple PyOpenMS-based pipeline for detection and visualization of candidate features originating from a genetically engineered biosynthetic gene cluster (gene deletions, overexpression, heterologous expression).

The input is calibrated, centroided .mzML files. msconvert form proteowizard is a usefull tool for converting your files.
Briefly, the workflow is as following:

1. Preprocessing with PyOpenMS, using the standard settings in config.yaml
2. Filtering of the feature table
3. Detection of unique features (default: present in WT, absent in KO)
4. A waterfall plot for each candidate feature, combined in one PDF

## Installation

Requires Python 3.12 or 3.13.

Recommended install in a conda environment:

Create env:
conda create -n bgcfeaturehunter python=3.13 pip

Install:
pip install git+https://github.com/Oliver-Christian-Larsen/BGCFeatureHunter

Inspect settings:
bgcfeaturehunter --help



To edit the code or settings, install from a clone instead:


git clone https://github.com/Oliver-Christian-Larsen/BGCFeatureHunter
cd BGCFeatureHunter
pip install -e .


The settings file is then 'src/bgcfeaturehunter/config.yaml'.

## Usage

Put your '.mzML' files in one folder. The group and medium options are case-insensitive **substrings of the filenames**, so make sure they identify your files unambiguously.

bgcfeaturehunter --mzml ./data --out ./output --wt WT --ko Delta
The single traces molecular formula does nothing currently.

Useful extras: '--media PDA YES', '--fdr', '--elemental', '--mass_spectrum'. Run 'bgcfeaturehunter --help' for all options.

The newest addition shows a full MS1 scan, for each peak, at the highest found intensity if called using the '--mass_spectrum' command. You can choose different settings, according to what you want to inspect. By default, it uses the 'adducts' settings. It then automatically draws sodium adducts and waterlosses, for you to inspect. You can manually add more adducts, and their mass differences in the config file.

Results are written to the output folder, including 'unique_features.csv' and 'waterfall.pdf'.

The piupeline now supports handling of MS2 spectra, where if you supply targeted MS2 runs of your features of interest, they will be scored with molecular networking, against itself. The consensus spectra will likewise be printed to the output folder in a .pdf file.

Molecular formula calculations are performed using the find-mfs v0.4.0 package.




Feel free to reach out @ ocl@bio.aau.dk.