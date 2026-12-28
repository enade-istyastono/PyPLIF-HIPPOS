Direct IFP
==========

PyPLIF-HIPPOS calculates protein-ligand interaction fingerprints directly from
coordinates using RDKit. The cross-platform workflow accepts a protein in PDB
format and ligand poses in MOL2 format. Open Babel is not required.

Inputs and structure selection
------------------------------

The protein chain must be selected explicitly. For PDB files with multiple
``MODEL`` records, ``model_index`` selects one model using a zero-based index.
``altloc_id`` selects an alternate-location identifier; the default is ``A``.
Use a blank value to select blank alternate locations. Hydrogens are not added
or regenerated. Hydrogen-bond geometry therefore uses only hydrogens already
present in the input structures.

MOL2 bond types provide ligand bond orders and aromaticity. Create the MOL2
coordinates and atom types with the molecular preparation software of your
choice.

Example configuration
---------------------

.. code-block:: text

    direct_ifp true
    protein protein.pdb
    protein_chain A
    model_index 0
    altloc_id A
    ligand_files pose1.mol2 pose2.mol2

    output_mode full full_nobb
    residue_name SER50 PHE81 LYS120
    residue_number 50 81 120
    full_outfile full_ifp.csv
    full_nobb_outfile full_nobb_ifp.csv

Instead of ``ligand_files``, use ``ligand_list`` for one text file containing
ligand paths, or ``multiple_ligand_list`` for several such list files. Each
pose is processed against the selected protein chain and model.

Fingerprint layout
------------------

Each selected residue contributes 10 bits to ``full`` and ``full_nobb`` output.
The first seven retain their prior order:

1. Hydrophobic
2. Aromatic face-to-face
3. Aromatic edge-to-face
4. Protein donor hydrogen bond
5. Protein acceptor hydrogen bond
6. Protein positive electrostatic interaction
7. Protein negative electrostatic interaction

The three appended bits are:

8. Cation–pi: ligand cation to protein aromatic ring
9. Pi–cation: ligand aromatic ring to protein cation
10. Halogen bond: ligand Cl, Br, or I donor to a protein acceptor

The distance and geometry defaults follow ProLIF 2.2.3. Hydrophobic and ionic
contacts use 4.5 Å cutoffs. Hydrogen bonds use a donor–acceptor cutoff of
3.5 Å and a D–H···A angle of 130–180°. Face-to-face pi stacking uses a
5.5 Å centroid cutoff, 0–35° plane angle, and 0–33° normal-to-centroid angle.
Edge-to-face uses 6.5 Å, 50–90° plane angle, 0–30° normal-to-centroid angle,
and an intersection-radius check of 1.5 Å. Cation–pi and pi–cation use a
4.5 Å centroid cutoff and 0–30° ring-normal angle. Halogen bonds use a
3.5 Å X···acceptor cutoff, 130–180° acceptor–X–donor angle, and 80–140°
X–acceptor–neighbor angle.

``full_nobb`` excludes protein-backbone contacts; ``full`` includes them when
``use_backbone yes`` is set (the default). Donor classification and angle
checks use explicit hydrogens from the input, as this workflow does not add
hydrogens. The full ProLIF acceptor/donor SMARTS are applied to ligand atoms;
protein amino-acid roles use HIPPOS residue atom maps plus the same geometric
criteria.

Similarity references must use the same 10-bit-per-residue layout as the
selected output. Seven-bit references from older versions need to be
regenerated before comparison.
