# BGCFeatureHunter

A simple PyOpenMS-based pipeline for detection and visualization of candidate features originating from a genetically engineered biosynthetic gene cluster (gene deletions, overexpression, heterologous expression). It is **strongly** advised to use at least 5 replicates of each group, all run consecutively. Less than 3 replicates is likely to give many false positives. If used to analyze features from heterologous expression analysis, and not gene knockout studies, use the --ko flag to point to the background, and --wt to point to the heterologous expression files.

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
To install the tagged version 0.2.0, install using:
```
pip install git+https://github.com/Oliver-Christian-Larsen/BGCFeatureHunter@v0.2.0
```

If you prefer the development build, install directly:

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


### Basic comparative workflow

Put your '.mzML' files in one folder. The group and medium options are case-insensitive **substrings of the filenames**, so make sure they identify your files unambiguously.


To analyze your files, name them according to their groups. By default, filenames are matched against "KO" and "WT" for the different genotypes. If your files are named differently, specify their names using the flags, as shown below, where a deletion genotype may be named 'Delta'. By default, the program only searches for WT and KO genotypes. If you also have an OE strain, specify it using the  `--oe` flag.

For an experiment, where calibrated and centroided .mzML files are placed in "./data", and you want the output in "./output":
```
bgcfeaturehunter --mzml ./data --out ./output
```

It may be your file names dont match the default WT/KO substrings. Specify your substrings to match, using the `--wt` or `--ko` flags. If your knockout is named something like: Your_Name_WildType_sample1.mzML, and Your_Name_GeneClusterDeletion_sample1.mzML you would do:

```
bgcfeaturehunter --wt WildType --ko GeneClusterDeletion
```


Often, different media are analyzed within a study. If you have more than two media present, it is advised to run the analysis separately, as the visualization can get messy. Media are likewise matched by substring matches, so for different runs using the media 'PDA' and 'YES', it would be specified as `--media PDA YES`. 


```
bgcfeaturehunter --media PDA YES
```


By default, the program runs the comparative workflow, saves the output to a ./output folder. Within this, there is a waterfall.pdf, for you to inspect, for all flagged unique features. This is sure to print some false-positives you may discard, but hopefully also some promising candidate leads.
In addition to the waterfall plot, the pipeline constructs a PCA plot, and mass-defect plot of your samples. They may assist you in detecting the metabolite of interest. 


### Additional Commands

It is highly advised to also run with the `--mass_spectrum` setting, to evaluate the most intense mass spectrum, for the WT and KO, in an annotated mirrorplot. You can choose different settings, according to what you want to inspect. By default, it uses the 'adducts' settings. It then automatically annotates potential sodium adducts, water losses, and more for you to inspect. You can manually add more adducts, and their mass differences in the config file. You may also use the 'isotopes' or 'full' settings to inspect either the isotopic envelope, or the entire detected mass spectrum. Alternatively, you may put in your own specified window using the `--ms1_range 'LOW' 'HIGH'`, specifying your window of choice. 

Using both the adducts and isotopes preset:

```
bgcfeaturehunter --mass_spectrum adducts isotopes
```

Using a costum preset (relative range around the detected m/z). If you wanted to inspect -5 Da to +18 Da of the detected ion, use:

```
bgcfeaturehunter --ms1_range -5 18
```

Note, you dont have to supply the `--mass_spectrum` flag, if supplying the mass range directly. 

By default, the noise threshold is set at 1e4. If your data is clean, it is advisable to lower this threshold using `--noise_threshold`, to investigate less intense features. If you instead want a noise threshold of 5e3, specify like so:

```
bgcfeaturehunter --noise_threshold 5000
```




To assess how frequently candidate features are identified under randomized sample assignments, use the `--fdr` flag.
Using the `--fdr` flag, the columns are shuffled, and then run through the unique detection algorithm. It is not a validated figure, but will give an idea of the likelihood of finding true positives.




### MS2 handling

The pipeline supports handling of MS2 spectra, where if you supply targeted MS2 runs (in .mzML format) of your features of interest. Put your files in a directory, and give the path to the `--ms2_dir` flag. The pipeline then constructs consensus MS2 spectra, and calculates a pair-wise modified cosine score between the entries. Additionally, a .pdf will show the MS2 spectra, for you to solve, and all will be saved in the output folder. If you have run a targeted acquisition in multiple runs, you may sum across files, using the `--ms2_merge_files` flag. The workflow may be run in a `--ms2_only` mode, where no comparative analysis is run. It is advised to run in this mode, after targeted MS2 acquisition.



### Logging and reproducibility

A log folder in the output folder will have the arguments parsed, the config, and CLI call.


Many different options await, many of them encompassing different thresholds, depending on your instrument. They can be found using the `bgcfeaturehunter --help` command, or in the config file.



## Citation
If you use this program, please cite using the CITATION.cff.
The workflow is based on multiple tools. If you use this software in a publication, please cite the following tools:

pandas (https://doi.org/10.5281/zenodo.3509134) (entire workflow) <br/>
NumPy (https://doi.org/10.1038/s41586-020-2649-2) (entire workflow)

### Graphics
matplotlib (https://doi.org/10.1109/MCSE.2007.55)


### Comparative workflow
OpenMS 3 (https://doi.org/10.1038/s41592-024-02197-7) (comparative workflow)<br/>
PyOpenMS (https://doi.org/10.1002/pmic.201300246) (comparative workflow)<br/>
scikit-learn (https://dl.acm.org/doi/10.1145/2786984.2786995) (PCA)

### MS2 and molecular networking
MatchMS (https://doi.org/10.26434/chemrxiv.15013584/v1) (Molecular networking, or summing across files) <br/>
NetworkX (https://doi.org/10.25080/TCWV9851) (Molecular network)

### Molecular Formula:
find-mfs v. 0.4.0 (https://github.com/mhagar/find-mfs) (The molecular formula calculation)<br/>
Please cite the listed papers on the github page as well.



## Contributing
Feel free to fork the project, and submit your pull-request, if you have any suggestions, or improvements. Otherwise, you are welcome to submit an issue, and I will look to implement the feature if relevant. Otherwise I am available @ ocl@bio.aau.dk if you have issues or ideas!