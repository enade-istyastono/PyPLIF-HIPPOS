import pytest
from types import SimpleNamespace

from pyplif_hippos.rdkit_direct import read_pdb
from pyplif_hippos.rdkit_direct import parse_ligand, parse_protein, get_rings
from pyplif_hippos.rdkit_direct import Atom, Molecule
from pyplif_hippos.ifp_processing import Residue, get_direct_bitstring


def _write_mol2(path, atoms, bonds=()):
    lines = ["@<TRIPOS>MOLECULE", path.stem, str(len(atoms)), str(len(bonds)), "0 0 0", "SMALL", "NO_CHARGES", "@<TRIPOS>ATOM"]
    lines.extend(atoms)
    lines.append("@<TRIPOS>BOND")
    lines.extend(bonds)
    path.write_text("\n".join(lines + [""]), encoding="ascii")


def _write_multimodel_pdb(path):
    path.write_text(
        "MODEL        1\n"
        "ATOM      1  N   ALA A   1       1.000   2.000   3.000  1.00 20.00           N\n"
        "ATOM      2  H   ALA A   1       1.100   2.100   3.100  1.00 20.00           H\n"
        "ATOM      3  CA  ALA B   1       4.000   5.000   6.000  1.00 20.00           C\n"
        "ENDMDL\n"
        "MODEL        2\n"
        "ATOM      4  N   GLY A   2       7.000   8.000   9.000  1.00 20.00           N\n"
        "ENDMDL\nEND\n",
        encoding="ascii",
    )


def test_read_pdb_requires_explicit_chain(tmp_path):
    pdb = tmp_path / "models.pdb"
    _write_multimodel_pdb(pdb)
    with pytest.raises(ValueError, match="chain_id must be explicit"):
        read_pdb(pdb, chain_id=None)


def test_read_pdb_selects_chain_and_model_without_adding_hydrogen(tmp_path):
    pytest.importorskip("rdkit")
    pdb = tmp_path / "models.pdb"
    _write_multimodel_pdb(pdb)

    mol = read_pdb(pdb, chain_id="A", model_index=0)

    assert mol.GetNumAtoms() == 2
    assert [atom.GetSymbol() for atom in mol.GetAtoms()] == ["N", "H"]
    assert {atom.GetPDBResidueInfo().GetChainId() for atom in mol.GetAtoms()} == {"A"}


def test_read_pdb_errors_for_missing_model_or_chain(tmp_path):
    pytest.importorskip("rdkit")
    pdb = tmp_path / "models.pdb"
    _write_multimodel_pdb(pdb)
    with pytest.raises(ValueError, match="model index 2 is unavailable"):
        read_pdb(pdb, chain_id="A", model_index=2)
    with pytest.raises(ValueError, match="No ATOM/HETATM records"):
        read_pdb(pdb, chain_id="Z")


def test_read_pdb_selects_altloc_explicitly(tmp_path):
    pytest.importorskip("rdkit")
    pdb = tmp_path / "altloc.pdb"
    atom_a = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C"
    atom_b = "ATOM      2  CA  ALA A   1       4.000   5.000   6.000  1.00 20.00           C"
    pdb.write_text(
        atom_a[:16] + "A" + atom_a[17:] + "\n" + atom_b[:16] + "B" + atom_b[17:] + "\nEND\n",
        encoding="ascii",
    )

    mol = read_pdb(pdb, chain_id="A", altloc_id="B")

    assert mol.GetNumAtoms() == 1
    assert mol.GetConformer().GetAtomPosition(0).x == pytest.approx(4.0)


def test_rdkit_direct_ifp_calculates_fingerprint(tmp_path):
    pytest.importorskip("rdkit")
    protein_path = tmp_path / "protein.pdb"
    ligand_path = tmp_path / "ligand.mol2"
    protein_path.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N\n"
        "ATOM      2  CA  ALA A   1       1.450   0.000   0.000  1.00 20.00           C\n"
        "ATOM      3  C   ALA A   1       2.000   1.400   0.000  1.00 20.00           C\n"
        "ATOM      4  O   ALA A   1       1.400   2.400   0.000  1.00 20.00           O\n"
        "ATOM      5  CB  ALA A   1       2.000  -1.300   0.000  1.00 20.00           C\nEND\n",
        encoding="ascii",
    )
    hydrophobic_atoms = ["1 C1 4.000 -1.300 0.000 C.3 1 LIG 0.000"]
    hydrophobic_bonds = []
    for idx, (x, y, z) in enumerate(((5.4, -1.3, 0), (2.6, -1.3, 0), (4, 0.1, 0), (4, -2.7, 0)), 2):
        hydrophobic_atoms.append("{} C{} {:.3f} {:.3f} {:.3f} C.3 1 LIG 0.000".format(idx, idx, x, y, z))
        hydrophobic_bonds.append("{} 1 {} 1".format(idx - 1, idx))
    _write_mol2(ligand_path, hydrophobic_atoms, hydrophobic_bonds)
    protein = parse_protein(protein_path, chain_id="A")
    ligand = parse_ligand(ligand_path)
    config = SimpleNamespace(
        residue_name=["ALA1"],
        residue_number=[1],
        use_backbone=True,
        output_mode={"full": True, "full_nobb": False},
        res_weight=[],
    )

    result = get_direct_bitstring(protein, [ligand], config)

    assert result["ALA1"].full_bits_list[0].to01() == "1000000000"


def test_rdkit_angle_uses_receiver_as_vertex(tmp_path):
    pytest.importorskip("rdkit")
    pdb = tmp_path / "angle.pdb"
    pdb.write_text(
        "HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00 20.00           C\n"
        "HETATM    2  C2  LIG L   1       1.000   0.000   0.000  1.00 20.00           C\n"
        "HETATM    3  C3  LIG L   1       0.000   1.000   0.000  1.00 20.00           C\nEND\n",
        encoding="ascii",
    )
    mol = parse_ligand(pdb, chain_id="L")

    assert Atom(mol.mol, 0).GetAngle(Atom(mol.mol, 1), Atom(mol.mol, 2)) == pytest.approx(90)


def test_rdkit_direct_ifp_detects_serine_donor_hbond(tmp_path):
    pytest.importorskip("rdkit")
    protein_path = tmp_path / "serine.pdb"
    ligand_path = tmp_path / "acceptor.mol2"
    protein_path.write_text(
        "ATOM      1  N   SER A   1       8.000   8.000   8.000  1.00 20.00           N\n"
        "ATOM      2  H   SER A   1       7.100   8.000   8.000  1.00 20.00           H\n"
        "ATOM      3  CA  SER A   1       9.400   8.000   8.000  1.00 20.00           C\n"
        "ATOM      4  C   SER A   1       9.900   9.300   8.000  1.00 20.00           C\n"
        "ATOM      5  O   SER A   1       9.300  10.300   8.000  1.00 20.00           O\n"
        "ATOM      6  CB  SER A   1       9.600   6.700   8.000  1.00 20.00           C\n"
        "ATOM      7  OG  SER A   1       0.000   0.000   0.000  1.00 20.00           O\n"
        "ATOM      8  HG  SER A   1       1.000   0.000   0.000  1.00 20.00           H\nEND\n",
        encoding="ascii",
    )
    _write_mol2(ligand_path, ["1 O1 2.800 0.000 0.000 O.2 1 LIG 0.000"])
    protein = parse_protein(protein_path, chain_id="A")
    ligand = parse_ligand(ligand_path)
    config = SimpleNamespace(
        residue_name=["SER1"], residue_number=[1],
        use_backbone=True,
        output_mode={"full": True, "full_nobb": False},
        res_weight=[],
    )

    result = get_direct_bitstring(protein, [ligand], config)

    assert result["SER1"].full_bits_list[0].to01() == "0001000000"


def test_rdkit_reads_aromatic_ring_bond_order_from_mol2(tmp_path):
    pytest.importorskip("rdkit")
    import math

    mol2 = tmp_path / "benzene.mol2"
    atoms = []
    bonds = []
    for i in range(6):
        angle = math.radians(60 * i)
        x, y = 1.40 * math.cos(angle), 1.40 * math.sin(angle)
        atoms.append("{} C{} {:.3f} {:.3f} 0.000 C.ar 1 BEN 0.000".format(i + 1, i + 1, x, y))
        bonds.append("{} {} {} ar".format(i + 1, i + 1, (i + 1) % 6 + 1))
    _write_mol2(mol2, atoms, bonds)

    rings = get_rings(parse_ligand(mol2))

    assert len(rings) == 1
    assert len(rings[0]) == 6


def test_rdkit_direct_ifp_detects_cation_pi(tmp_path):
    pytest.importorskip("rdkit")
    protein_path = tmp_path / "phe.pdb"
    ligand_path = tmp_path / "cation.mol2"
    protein_path.write_text(
        "ATOM      1  N   PHE A   1      20.000  20.000   0.000  1.00 20.00           N\n"
        "ATOM      2  CA  PHE A   1      21.450  20.000   0.000  1.00 20.00           C\n"
        "ATOM      3  C   PHE A   1      22.000  21.400   0.000  1.00 20.00           C\n"
        "ATOM      4  O   PHE A   1      21.400  22.400   0.000  1.00 20.00           O\n"
        "ATOM      5  CB  PHE A   1      22.000  18.700   0.000  1.00 20.00           C\n"
        "ATOM      6  CG  PHE A   1       1.400   0.000   0.000  1.00 20.00           C\n"
        "ATOM      7  CD1 PHE A   1       0.700   1.212   0.000  1.00 20.00           C\n"
        "ATOM      8  CE1 PHE A   1      -0.700   1.212   0.000  1.00 20.00           C\n"
        "ATOM      9  CZ  PHE A   1      -1.400   0.000   0.000  1.00 20.00           C\n"
        "ATOM     10  CE2 PHE A   1      -0.700  -1.212   0.000  1.00 20.00           C\n"
        "ATOM     11  CD2 PHE A   1       0.700  -1.212   0.000  1.00 20.00           C\nEND\n",
        encoding="ascii",
    )
    atoms = ["1 N1 0.000 0.000 4.000 N.4 1 LIG 0.000"]
    bonds = []
    for idx, (x, y, z) in enumerate(((1.4, 0, 4), (-1.4, 0, 4), (0, 1.4, 4), (0, -1.4, 4)), 2):
        atoms.append("{} C{} {:.3f} {:.3f} {:.3f} C.3 1 LIG 0.000".format(idx, idx, x, y, z))
        bonds.append("{} 1 {} 1".format(idx - 1, idx))
    _write_mol2(ligand_path, atoms, bonds)
    protein = parse_protein(protein_path, chain_id="A")
    ligand = parse_ligand(ligand_path)
    config = SimpleNamespace(
        residue_name=["PHE1"], residue_number=[1], use_backbone=True,
        output_mode={"full": True, "full_nobb": False}, res_weight=[],
    )

    result = get_direct_bitstring(protein, [ligand], config)

    assert ligand.mol.GetAtomWithIdx(0).GetFormalCharge() == 1
    assert result["PHE1"].full_bits_list[0][7]


def test_rdkit_direct_ifp_detects_pi_cation(tmp_path):
    pytest.importorskip("rdkit")
    import math

    protein_path = tmp_path / "lysine.pdb"
    ligand_path = tmp_path / "benzene.mol2"
    protein_path.write_text(
        "ATOM      1  N   LYS A   1      20.000  20.000   0.000  1.00 20.00           N\n"
        "ATOM      2  CA  LYS A   1      21.450  20.000   0.000  1.00 20.00           C\n"
        "ATOM      3  C   LYS A   1      22.000  21.400   0.000  1.00 20.00           C\n"
        "ATOM      4  O   LYS A   1      21.400  22.400   0.000  1.00 20.00           O\n"
        "ATOM      5  CB  LYS A   1      20.000  18.700   0.000  1.00 20.00           C\n"
        "ATOM      6  CG  LYS A   1      18.700  18.000   0.000  1.00 20.00           C\n"
        "ATOM      7  CD  LYS A   1      17.400  18.700   0.000  1.00 20.00           C\n"
        "ATOM      8  CE  LYS A   1      16.100  18.000   0.000  1.00 20.00           C\n"
        "ATOM      9  NZ  LYS A   1       0.000   0.000   4.000  1.00 20.00           N\nEND\n",
        encoding="ascii",
    )
    atoms = []
    bonds = []
    for i in range(6):
        angle = math.radians(i * 60)
        x, y = 1.40 * math.cos(angle), 1.40 * math.sin(angle)
        atoms.append("{} C{} {:.3f} {:.3f} 0.000 C.ar 1 BEN 0.000".format(i + 1, i + 1, x, y))
        bonds.append("{} {} {} ar".format(i + 1, i + 1, (i + 1) % 6 + 1))
    _write_mol2(ligand_path, atoms, bonds)
    protein = parse_protein(protein_path, chain_id="A")
    ligand = parse_ligand(ligand_path)
    config = SimpleNamespace(
        residue_name=["LYS1"], residue_number=[1], use_backbone=True,
        output_mode={"full": True, "full_nobb": False}, res_weight=[],
    )

    result = get_direct_bitstring(protein, [ligand], config)

    assert result["LYS1"].full_bits_list[0][8]


def test_rdkit_direct_ifp_detects_halogen_bond(tmp_path):
    pytest.importorskip("rdkit")
    protein_path = tmp_path / "serine.pdb"
    ligand_path = tmp_path / "chloro.mol2"
    protein_path.write_text(
        "ATOM      1  N   SER A   1      20.000  20.000   0.000  1.00 20.00           N\n"
        "ATOM      2  CA  SER A   1      21.450  20.000   0.000  1.00 20.00           C\n"
        "ATOM      3  C   SER A   1      22.000  21.400   0.000  1.00 20.00           C\n"
        "ATOM      4  O   SER A   1      21.400  22.400   0.000  1.00 20.00           O\n"
        "ATOM      5  CB  SER A   1       4.300   1.200   0.000  1.00 20.00           C\n"
        "ATOM      6  OG  SER A   1       3.800   0.000   0.000  1.00 20.00           O\nEND\n",
        encoding="ascii",
    )
    _write_mol2(
        ligand_path,
        ["1 C1 0.000 0.000 0.000 C.3 1 LIG 0.000", "2 CL1 1.700 0.000 0.000 Cl 1 LIG 0.000"],
        ["1 1 2 1"],
    )
    protein = parse_protein(protein_path, chain_id="A")
    ligand = parse_ligand(ligand_path)
    config = SimpleNamespace(
        residue_name=["SER1"], residue_number=[1], use_backbone=True,
        output_mode={"full": True, "full_nobb": False}, res_weight=[],
    )

    result = get_direct_bitstring(protein, [ligand], config)

    assert result["SER1"].full_bits_list[0][9]


def test_prolif_pi_stacking_geometry_filters_and_classifies():
    pytest.importorskip("rdkit")
    import math
    from rdkit import Chem

    def ring_atoms(center, normal):
        coords = []
        for i in range(6):
            angle = math.radians(i * 60)
            if normal == "z":
                coords.append((center[0] + math.cos(angle), center[1] + math.sin(angle), center[2]))
            else:
                coords.append((center[0], center[1] + math.cos(angle), center[2] + math.sin(angle)))
        mol = Chem.RWMol()
        for _ in coords:
            mol.AddAtom(Chem.Atom("C"))
        raw = mol.GetMol()
        conformer = Chem.Conformer(len(coords))
        for idx, point in enumerate(coords):
            conformer.SetAtomPosition(idx, point)
        raw.AddConformer(conformer)
        return Molecule(raw, "", has_bond_orders=True).atoms

    face = Residue._pi_stacking_type(
        ring_atoms((0, 0, 0), "z"), ring_atoms((0, 0, 4), "z")
    )
    edge = Residue._pi_stacking_type(
        ring_atoms((0, 0, 0), "z"), ring_atoms((0, 0, 3), "x")
    )
    off_axis = Residue._pi_stacking_type(
        ring_atoms((0, 0, 0), "z"), ring_atoms((4, 0, 0), "z")
    )

    assert face == 1
    assert edge == 2
    assert off_axis is None
