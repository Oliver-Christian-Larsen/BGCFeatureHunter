# BGCFeatureHunter

A simple PyOpenMS-based pipeline for detection and visualization of candidate features originating from a genetically engineered biosynthetic gene cluster (gene deletions, overexpression, heterologous expression). If used to analyze features from heterologous expression analysis, and not gene knockout studies, use the --ko flag to point to the background, and --wt to point to the heterologous expression files.

The input is calibrated, centroided .mzML files. msconvert from ProteoWizard is a useful tool for converting your files.
Briefly, the workflow is as follows:

1. Preprocessing with PyOpenMS, using the standard settings in config.yaml
2. Filtering of the feature table
3. Detection of unique features (default: present in WT, absent in KO)
4. A waterfall plot for each candidate feature, combined in one PDF


The user then acquires targeted MS2 spectra, for the features of interest. DDA/DIA is not supported, as a targeted acquisition is preferred from the often low-intensity features of novel BGCs.

5. Creation of consensus-spectra
6. Molecular networking of consensus spectra


## Installation

Requires Python 3.12 or 3.13.

Recommended install in a conda environment:

Create env:
```
conda create -n bgcfeaturehunter python=3.13 pip
```
Activate your environment:
```
conda activate bgcfeaturehunter
```
Install:
```
pip install git+https://github.com/Oliver-Christian-Larsen/BGCFeatureHunter
```
Inspect settings:
```
bgcfeaturehunter --help
```
To edit the code or settings, install from a clone instead:
```
git clone https://github.com/Oliver-Christian-Larsen/BGCFeatureHunter
cd BGCFeatureHunter
pip install -e .
```

The settings file is then 'src/bgcfeaturehunter/config.yaml'.

## Usage

Put your '.mzML' files in one folder. The group and medium options are case-insensitive **substrings of the filenames**, so make sure they identify your files unambiguously.

To analyze your files, name them according to their groups. By default, filenames are matched against "KO" and "WT" for the different genotypes. If your files are named differently, specify their names using the flags, as shown below, where a deletion genotype may be named 'Delta'. If no `--oe` flag is supplied, it will not be used, even if present. The .mzML files would be placed in the folder "data", and the output will be written to "./output".
```
bgcfeaturehunter --mzml ./data --out ./output --wt WT --ko Delta
```

Often, different media are analyzed within a study. If you have more than two media present, it is advised to run the analysis separately, as the visualization can get messy. Media are likewise matched by substring matches, so for different runs using the media 'PDA' and 'YES', it would be specified as `--media PDA YES`. By default the noise threshold is set at 1e4. If your data is clean, it is advisable to lower this threshold using `--noise_threshold`, to investigate less intense features. 

By default, only the comparative workflow, a PCA and mass-defect plot, and waterfall of unique features are run. It is advised to also run with the `--mass_spectrum` setting, to evaluate the most intense mass spectrum, for the WT and KO, in an annotated mirrorplot. You can choose different settings, according to what you want to inspect. By default, it uses the 'adducts' settings. It then automatically draws sodium adducts, water losses, and more for you to inspect. You can manually add more adducts, and their mass differences in the config file. You may also use the 'isotopes' or 'full' settings to inspect either the isotopic envelope, or the entire detected mass spectrum. Alternatively, you may put in your own specified window using the `--ms1_range 'LOW' 'HIGH'`, specifying your window of choice. 


Using the `--fdr` flag, the columns are shuffled, to get a sense of the false-discovery rate within your experiment. It is not a validated figure, but will give an idea of the likelihood of finding true positives.

Many different options await, many of them encompassing different thresholds, depending on your instrument. They can be found using the `bgcfeaturehunter --help` command, or in the config file.


The results are found in the output folder, including `waterfall.pdf`, a waterfall plot of the flagged unique features, different plots, and MS2 results, if supplied.


The pipeline supports handling of MS2 spectra, where if you supply targeted MS2 runs (in .mzML format) of your features of interest. Put your files in a directory, and give the path to the `--ms2_dir` flag. The pipeline then constructs consensus MS2 spectra, and calculates a pair-wise modified cosine score between the entries. Additionally, a .pdf will show the MS2 spectra, for you to solve. If you have run a targeted acquisition in multiple runs, you may sum across files, using the `--ms2_merge_files` flag. The workflow may be run in a `--ms2_only` mode, where no comparative analysis is run. It is advised to run in this mode, after targeted MS2 acquisition.

A config folder in the output folder will have the arguments parsed, the config, and CLI call.

## Citation
The workflow is based on multiple tools. If you use this software in a publication, please cite the following tools:

pandas (https://doi.org/10.5281/zenodo.3509134) (entire workflow) <br/>
NumPy (https://doi.org/10.1038/s41586-020-2649-2) (entire workflow)

### Graphics
matplotlib (https://doi.org/10.1109/MCSE.2007.55)


### Comparative workflow
OpenMS 3 (https://doi.org/10.1038/s41592-024-02197-7) (comparative workflow)<br/>
PyOpenMS (https://doi.org/10.1002/pmic.201300246) (comparative workflow)<br/>
scikit-learn (https://dl.acm.org/doi/10.1145/2786984.2786995) (PCA)

### Comparative workflow
MatchMS (https://doi.org/10.26434/chemrxiv.15013584/v1) (Molecular networking, or summing across files) <br/>
NetworkX (https://doi.org/10.25080/TCWV9851) (Molecular network)

### Molecular Formula:
find-mfs v. 0.4.0 (https://github.com/mhagar/find-mfs) (The molecular formula calculation)<br/>
Please cite the listed papers on the github page as well.




Feel free to reach out @ ocl@bio.aau.dk, or leave any issues if you find some, or have suggestions.