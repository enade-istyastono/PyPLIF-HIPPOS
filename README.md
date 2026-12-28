# PyPLIF HIPPOS: RDKit Direct Interaction Fingerprinting

[![GitHub Actions Build Status](https://github.com/radifar/PyPLIF-HIPPOS/workflows/CI/badge.svg)](https://github.com/radifar/PyPLIF-HIPPOS/actions?query=workflow%3ACI)
[![Language grade: Python](https://img.shields.io/lgtm/grade/python/g/radifar/PyPLIF-HIPPOS.svg?logo=lgtm&logoWidth=18)](https://lgtm.com/projects/g/radifar/PyPLIF-HIPPOS/context:python)
[![codecov](https://codecov.io/gh/radifar/pyplif-hippos/branch/main/graph/badge.svg)](https://codecov.io/gh/radifar/pyplif-hippos/branch/main)   
[![Anaconda-Server Badge](https://img.shields.io/badge/Install%20with-conda-green.svg?style=flat)](https://anaconda.org/conda-forge/pyplif-hippos)
[![Documentation Status](https://readthedocs.org/projects/pyplif-hippos/badge/?version=latest&style=flat)](https://pyplif-hippos.readthedocs.io/en/latest/)
[![DOI:10.1021/acs.jcim.0c00305](https://zenodo.org/badge/DOI/10.1021/acs.jcim.0c00305.svg)](https://doi.org/10.1021/acs.jcim.0c00305)   
[![Anaconda-Server Badge](https://img.shields.io/conda/dn/conda-forge/pyplif-hippos?color=green)](https://anaconda.org/conda-forge/pyplif-hippos)
[![Hits](https://hits.seeyoufarm.com/api/count/incr/badge.svg?url=https%3A%2F%2Fgithub.com%2Fradifar%2Fpyplif-hippos&title=visitor%20today%2Ftotal)](https://hits.seeyoufarm.com)

<p align="center">
  <img alt="Icons made by Freepik from Flaticon is licensed by CC 3.0 BY" src="docs/source/hippopotamus_small.png">
</p>

<p align="center">Icons made by <a href="https://www.freepik.com/">Freepik</a> from <a href="http://www.flaticon.com">Flaticon</a> is licensed by CC 3.0 BY</p>

PyPLIF-HIPPOS calculates protein-ligand interaction fingerprints from a protein PDB and ligand MOL2 poses. The direct IFP workflow uses RDKit and does not require Open Babel. The PDB chain, model, and alternate location are selected explicitly; ligand bond orders and aromaticity come from MOL2.

The project is an updated direct-IFP branch of [PyPLIF-HIPPOS](https://github.com/radifar/PyPLIF-HIPPOS), written in Python.

<p align="center">
  <img alt="Table of Content Abstract Graphic JCIM" src="docs/source/toc-abstract-graphics_small.png">
</p>

<p align="center">Reprinted with permission from https://doi.org/10.1021/acs.jcim.0c00305. Copyright 2020 American Chemical Society.</p>

<p align="center">
  <img alt="PyPLIF output from PyPLIF publication" src="docs/source/pyplif.png">
</p>

<p align="center">Illustration by Radifar et al (2013) from <a href="http://www.bioinformation.net/009/97320630009325.htm">Bioinformation.net</a> is licensed by <a href="http://creativecommons.org/licenses/by/4.0">CC 4.0 BY</a>

## Quick Installation

From the repository root, install with:

`python -m pip install .`

## How to Use HIPPOS

Start with the [installation guide](docs/source/installation.rst), then see the
[direct IFP guide](docs/source/direct-ifp-mode.rst) and
[configuration options](docs/source/hippos-config.rst).

## Ideas for Improvement? Found Bug(s)?

If you have any idea for improvement or found bug to report feel free to write them [here](https://github.com/radifar/PyPLIF-HIPPOS/issues).

## Citing HIPPOS

If you are using HIPPOS please cite this paper:

Istyastono, E., Radifar, M., Yuniarti, N., Prasasty, V. and Mungkasi, S., 2020. 
PyPLIF HIPPOS: A Molecular Interaction Fingerprinting Tool for Docking Results 
of AutoDock Vina and PLANTS. Journal of Chemical Information and Modeling, 60(8), pp.3697-3702.
https://doi.org/10.1021/acs.jcim.0c00305

## Acknowledgment

This project has received funding from the [National Agency for Research and Innovation](https://international.ristekdikti.go.id/) (Indonesia)
under grant agreement No. 807.7/LL5/PG/2020. This project has been restructured based on the
[MOLSSI Computational Molecular Science Python Cookiecutter](https://github.com/molssi/cookiecutter-cms)
version 1.3, and benefited greatly from [MOLSSI Python Package Development Best Practices](https://molssi.org/2020/04/20/may-webinar-series-python-package-development/)
workshop.


-----

&copy; Copyright 2021, Muhammad Radifar & Enade Perdana Istyastono

Interaction detection follows ProLIF 2.2.3-style defaults for hydrophobic, hydrogen-bond, ionic, aromatic, cation-pi, and halogen-bond geometry.
