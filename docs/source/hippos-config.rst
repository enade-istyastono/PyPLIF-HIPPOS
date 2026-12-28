HIPPOS Configuration Options
============================

This branch supports direct IFP using RDKit. The protein input must be PDB and ligand inputs must be MOL2. Options without a default are required. File names must not contain spaces.

You can also inserting comments at the beginning of the line or after the option-value pair by inserting the ``#`` sign before the comment. Everything inserted after the ``#`` sign will be ignored by the software.

Basic Options
-------------

* **direct_ifp**

	Set to ``true`` to run the direct IFP workflow.

* **protein_chain**
	value: one PDB chain identifier, for example ``A``

	Required. Selects the protein chain explicitly. Use ``blank`` for a blank chain identifier.

* **model_index** (optional)
	value: zero-based PDB model number, default ``0``

	Selects one PDB MODEL explicitly. The default is the first model.

* **altloc_id** (optional)
	value: one alternate-location identifier, default ``A``

	Selects PDB alternate-location records. Use ``blank`` for blank altloc records.

Input Options
-------------

* **residue_name**
	value: ``list of residue_name`` , eg. ``ASP107 SER111 THR112``
	
	Residue labels used in the fingerprint output, each separated by a space.
	
* **residue_number**
	value: ``list of residue_number`` , eg. ``80 84 85``
	
	PDB residue numbers matching the labels above, each separated by a space.
	
* **similarity_coef** (optional)
	value: ``list of similarity_coef`` , eg. ``tanimoto`` or ``mcconnaughey`` or ``tanimoto mcconnaughey``
	
	If the value is set then **full_ref** or **full_nobb_ref** (matching the selected output_mode)
	must be provided, so interaction fingerprint can be compared against reference.

	* **full_ref**
		value: ``bitstring1 bitstring2 ... n``
		
		At least 1 uniform bitstring must be provided

	* **full_nobb_ref**
		value: ``bitstring1 bitstring2 ... n``
		
		At least 1 uniform bitstring must be provided

* **protein**
	value: ``protein file name`` , eg. ``protein.pdb``
	
	Protein structure in PDB format.

* **ligand_files**
	value: ``list of ligand name`` , eg. ``pose1.mol2 pose2.mol2``
	
	One or more MOL2 ligand pose files. MOL2 bond types carry the ligand bond order and aromaticity information.

* **ligand_list**
	value: ``a file containing ligand file names`` , eg. ``ligand_list.txt``
	
	The name of the file that contain ligand file names.

* **multiple_ligand_list**
	value: ``list of file containing ligand file names`` , eg. ``ligand_list1.txt ligand_list2.txt ligand_list3.txt``
	
	The list of file that contain ligand file names.

Output Options
--------------

* **full_outfile** (optional)
	value: ``full_output_file_name`` , default: ``full_ifp.csv``
	
	Only used by ``full`` output_mode. It is recommended to use the csv extensions for clarity.

* **full_nobb_outfile** (optional)
	value: ``full_output_file_name`` , default: ``full_nobb_ifp.csv``
	
	Only used by ``full_nobb`` output_mode. It is recommended to use the csv extensions for clarity.

* **sim_outfile** (optional)
	value: ``similarity_output_file_name``, default: ``similarity.csv``
	
	Only used when the similarity coefficient is calculated.

* **logfile** (optional)
	value: ``log_file_name`` , default: ``hippos.log``
	
.. _advanced-options:
	
Advanced Options
----------------

* **output_mode** (optional)
	value: ``list of output_mode`` , default: ``full``, options: ``full`` and ``full_nobb``
	
	Use one or both values, separated by spaces. If omitted, ``full`` is used.
