.. HIPPOS documentation master file, created by
   sphinx-quickstart on Fri Dec  7 13:14:20 2018.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Welcome to PyPLIF HIPPOS's documentation!
=========================================

PyPLIF HIPPOS: RDKit Direct Interaction Fingerprinting
------------------------------------------------------

.. image:: hippopotamus.png
   :alt: Icons made by Freepik from Flaticon is licensed by CC 3.0 BY
   :align: center
   :scale: 45%

.. raw:: html
   :file: attribution-hippos.html

This branch calculates direct protein-ligand interaction fingerprints using RDKit. It takes a PDB protein and MOL2 ligand poses, with explicit PDB chain, model, and alternate-location selection. MOL2 provides ligand bond orders and aromaticity.


.. image:: toc-abstract-graphics_small.png
   :alt: Table of Content Abstract Graphic JCIM
   :align: center

Reprinted with permission from https://doi.org/10.1021/acs.jcim.0c00305. Copyright 2020 American Chemical Society.

.. image:: pyplif.png
   :alt: PyPLIF output from PyPLIF publication
   :align: center

.. raw:: html
   :file: attribution-pyplif.html

Citing HIPPOS
-------------

If you are using HIPPOS please cite this paper:

Istyastono, E., Radifar, M., Yuniarti, N., Prasasty, V. and Mungkasi, S., 2020.
PyPLIF HIPPOS: A Molecular Interaction Fingerprinting Tool for Docking Results
of AutoDock Vina and PLANTS. Journal of Chemical Information and Modeling.
https://doi.org/10.1021/acs.jcim.0c00305

Acknowledgment
--------------

This project has received funding from the `Indonesian National Research and Innovation Agency <https://international.ristekdikti.go.id/>`_
under grant agreement No. 807.7/LL5/PG/2020. This project has been restructured based on the
`MOLSSI Computational Molecular Science Python Cookiecutter <https://github.com/molssi/cookiecutter-cms>`_
version 1.3, and benefited greatly from `MOLSSI Python Package Development Best Practices <https://molssi.org/2020/04/20/may-webinar-series-python-package-development/>`_
workshop.

.. toctree::
   :maxdepth: 2
   :caption: Contents:
   
   installation
   direct-ifp-mode
   hippos-config
   license

