Installation
============

Requirements
------------

* Python 3.9 or newer
* RDKit
* NumPy
* bitarray

Open Babel is not required.

Install from the repository root using pip:

::

    python -m pip install .

The package provides the ``hippos`` command for direct interaction fingerprinting.
Use a PDB file for the protein and MOL2 files for ligand poses. The PDB chain
and model are selected explicitly in the configuration file.

For development, install the test dependencies too:

::

    python -m pip install . pytest
    python -m pytest tests/test_rdkit_direct.py
