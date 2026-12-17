# takacs_mylarshchikov_et_al
Code and notebooks that reproduce the figure panels of:

> Takacs Z\*, Mylarshchikov D\*, Kolesnikova S, Langer CCH, Goloborodko A, Gerlich DW (2026).
> Nested TAD hierarchy defines cohesion zones on replicated chromosomes.
> *The EMBO Journal* 45(19): 6883–6913. https://doi.org/10.1038/s44318-026-00902-0
> \*equal contribution

## Data
- Processed sequencing data: BioStudies [S-BSST2754](https://www.ebi.ac.uk/biostudies/studies/S-BSST2754)
- Raw ChIP-seq and Hi-C reads: ENA [PRJEB108635](https://www.ebi.ac.uk/ena/browser/view/PRJEB108635)

## Repository structure
This repository contains two folders:
1. [notebooks](/notebooks): Jupyter notebooks for data analysis and visualization of the figure panels.
2. [assets](/assets): code to create supporting datasets used for analysis from processed ChIP-seq and Hi-C data.

Refer to individual folders for the detailed information.

## How to run
Jupyter notebooks and code in assets can be run with a dedicated Singularity image [gerlichlab/replchromconf-jupyterlab](https://github.com/gerlichlab/replchromconf-jupyterlab). Currently, OnTAD for TAD calling needs to be installed separately.

## Citation
If you use this code, please cite the paper above. GitHub's "Cite this repository" button gives APA and BibTeX.
