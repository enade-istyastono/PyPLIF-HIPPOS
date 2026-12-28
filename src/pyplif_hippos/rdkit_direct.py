"""RDKit structure selection for the direct-IFP workflow.

Only atoms present in the input are retained; this reader never adds
hydrogens. PDB chain and MODEL selection are explicit so results do not
silently depend on file ordering.
"""

from pathlib import Path
import math

import numpy as np


def _chem():
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ImportError(
            "RDKit direct IFP needs RDKit. Install with `conda install -c "
            "conda-forge rdkit` or `python -m pip install rdkit`."
        ) from exc
    return Chem


def read_pdb(path, *, chain_id, model_index=0, altloc_id="A", sanitize=False):
    """Read one PDB MODEL and one chain into an RDKit molecule.

    ``chain_id`` is required; pass ``''`` to select blank-chain records.
    ``model_index`` is zero-based among MODEL records (or the sole implicit
    model when MODEL records are absent). Existing hydrogens are preserved.
    HETATM records are retained, including nonstandard residues and ligands.
    """
    if chain_id is None:
        raise ValueError("chain_id must be explicit; use '' for a blank PDB chain")
    if len(chain_id) > 1:
        raise ValueError("PDB chain_id must be one character")
    if not isinstance(model_index, int) or model_index < 0:
        raise ValueError("model_index must be a non-negative integer")
    if len(altloc_id) != 1:
        raise ValueError("altloc_id must be one character; use a blank string for blank altloc")

    source = Path(path)
    lines = source.read_text(encoding="ascii", errors="replace").splitlines()
    models = []
    current = []
    has_models = any(line.startswith("MODEL ") for line in lines)
    active = not has_models
    for line in lines:
        if line.startswith("MODEL "):
            if active and current:
                models.append(current)
            current = []
            active = len(models) == model_index
            continue
        if line.startswith("ENDMDL"):
            if active:
                models.append(current)
            current = []
            active = False
            continue
        if active:
            current.append(line)
    if active and current:
        models.append(current)
    if model_index >= len(models):
        raise ValueError(
            "PDB model index {} is unavailable in {} ({} model(s))".format(
                model_index, source, len(models)
            )
        )

    selected = []
    for line in models[model_index]:
        if (
            line.startswith(("ATOM  ", "HETATM"))
            and line[21:22] == chain_id
            and line[16:17] in (" ", altloc_id)
        ):
                # RDKit's PDB reader may independently discard non-A altlocs;
                # after our explicit selection, normalize the chosen altloc.
                selected.append(line[:16] + " " + line[17:])
    if not selected:
        shown = "blank" if chain_id == "" else repr(chain_id)
        raise ValueError("No ATOM/HETATM records for chain {} in {}".format(shown, source))
    pdb_block = "\n".join(selected + ["END", ""])
    mol = _chem().MolFromPDBBlock(
        pdb_block, sanitize=sanitize, removeHs=False, proximityBonding=True
    )
    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError("RDKit could not parse selected PDB atoms from {}".format(source))
    return mol


class Atom:
    """Small geometry/chemistry adapter used by HIPPOS direct IFP."""

    def __init__(self, mol, index):
        self.mol = mol
        self.index = index
        self.atom = mol.GetAtomWithIdx(index)

    def GetId(self):
        return self.index

    def GetAtomicNum(self):
        return self.atom.GetAtomicNum()

    def GetPartialCharge(self):
        return float(self.atom.GetFormalCharge())

    def IsPolarHydrogen(self):
        if self.GetAtomicNum() != 1:
            return False
        return any(n.GetAtomicNum() in (7, 8, 16) for n in self.atom.GetNeighbors())

    def IsConnected(self, other):
        return self.mol.GetBondBetweenAtoms(self.index, other.index) is not None

    def IsHbondDonor(self):
        return self.GetAtomicNum() in (7, 8, 16) and any(
            n.GetAtomicNum() == 1 for n in self.atom.GetNeighbors()
        )

    def IsHbondAcceptor(self):
        return self.GetAtomicNum() in (7, 8, 16) and self.atom.GetFormalCharge() <= 0

    def MatchesSMARTS(self, smarts):
        query = _chem().MolFromSmarts(smarts)
        if query is None:
            return False
        return any(self.index == match[0] for match in self.mol.GetSubstructMatches(query))

    def _point(self):
        if self.mol.GetNumConformers() == 0:
            raise ValueError("PDB molecule has no coordinate conformer")
        p = self.mol.GetConformer().GetAtomPosition(self.index)
        return np.array((p.x, p.y, p.z), dtype=float)

    def GetDistance(self, other):
        return float(np.linalg.norm(self._point() - other._point()))

    def GetAngle(self, middle, last):
        # Open Babel's GetAngle(a, b) treats the receiver as the vertex.
        a = middle._point() - self._point()
        b = last._point() - self._point()
        denom = np.linalg.norm(a) * np.linalg.norm(b)
        if denom == 0:
            return 0.0
        return math.degrees(math.acos(float(np.clip(np.dot(a, b) / denom, -1, 1))))


class Residue:
    def __init__(self, mol, atom_indices, name, number, chain_id):
        self.name = name
        self.number = number
        self.chain_id = chain_id
        self.atoms = [Atom(mol, i) for i in atom_indices]

    def GetName(self):
        return self.name


class Molecule:
    def __init__(self, mol, chain_id, has_bond_orders=False):
        self.mol = mol
        self.chain_id = chain_id
        self.has_bond_orders = has_bond_orders
        self.atoms = [Atom(mol, i) for i in range(mol.GetNumAtoms())]
        ordered = {}
        for atom in mol.GetAtoms():
            info = atom.GetPDBResidueInfo()
            if info is None:
                key, name, number, chain = ("", "UNK", 0, chain_id)
            else:
                chain = info.GetChainId().strip()
                key = (chain, info.GetResidueNumber(), info.GetInsertionCode().strip())
                name = info.GetResidueName().strip()
                number = info.GetResidueNumber()
            if chain != chain_id:
                continue
            ordered.setdefault(key, {"name": name, "number": number, "indices": []})
            ordered[key]["indices"].append(atom.GetIdx())
        self.residues = [
            Residue(mol, v["indices"], v["name"], v["number"], chain_id)
            for v in ordered.values()
        ]

    def GetAtom(self, index):
        """Return atom by zero-based RDKit index (used for ring paths)."""
        return self.atoms[index]

    def GetAtomById(self, index):
        return self.atoms[index]

    def GetResidue(self, index):
        try:
            return self.residues[index]
        except IndexError as exc:
            raise ValueError("residue index {} is not present in selected chain".format(index)) from exc

    def GetResidueByNumber(self, number, name=None):
        matches = [res for res in self.residues if res.number == int(number)]
        if name:
            matches = [res for res in matches if res.name == name]
        if len(matches) != 1:
            raise ValueError(
                "PDB residue {}{} resolves to {} residues in chain {}".format(
                    name or "", number, len(matches), self.chain_id or "(blank)"
                )
            )
        return matches[0]


def parse_protein(path, *, chain_id, model_index=0, altloc_id="A"):
    return Molecule(
        read_pdb(
            path, chain_id=chain_id, model_index=model_index, altloc_id=altloc_id
        ),
        chain_id,
    )


def read_mol2(path):
    """Read one Tripos MOL2 molecule, preserving atom/bond types and coords."""
    Chem = _chem()
    sections = {}
    current = None
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("@<TRIPOS>"):
            current = line[9:].strip().upper()
            sections.setdefault(current, [])
        elif current and line.strip() and not line.lstrip().startswith("#"):
            sections[current].append(line.strip())
    if "ATOM" not in sections or "BOND" not in sections:
        raise ValueError("MOL2 must contain ATOM and BOND sections: {}".format(path))

    rw = Chem.RWMol()
    coordinates = []
    atom_ids = {}
    for line in sections["ATOM"]:
        fields = line.split()
        if len(fields) < 6:
            raise ValueError("Malformed MOL2 atom record: {}".format(line))
        atom_id, name = int(fields[0]), fields[1]
        xyz = tuple(float(v) for v in fields[2:5])
        tripos_type = fields[5].lower()
        atom_type = fields[5].split(".", 1)[0]
        if atom_type.upper() == "DU":
            atom_type = "*"
        atom = Chem.Atom(atom_type.capitalize() if atom_type != "*" else 0)
        # Tripos encodes common formal-charge classes in the atom type. The
        # MOL2 charge column is a partial charge and must not be treated as
        # an integer formal charge.
        if tripos_type == "n.4":
            atom.SetFormalCharge(1)
        elif tripos_type == "o.co2":
            atom.SetFormalCharge(-1)
        atom.SetProp("_TriposAtomName", name)
        atom_ids[atom_id] = rw.AddAtom(atom)
        coordinates.append(xyz)

    aromatic_pairs = []
    for line in sections["BOND"]:
        fields = line.split()
        if len(fields) < 4:
            raise ValueError("Malformed MOL2 bond record: {}".format(line))
        begin, end, kind = atom_ids[int(fields[1])], atom_ids[int(fields[2])], fields[3].lower()
        if kind == "ar":
            rw.AddBond(begin, end, Chem.BondType.AROMATIC)
            aromatic_pairs.append((begin, end))
        elif kind in ("1", "am", "du", "un"):
            rw.AddBond(begin, end, Chem.BondType.SINGLE)
        elif kind == "2":
            rw.AddBond(begin, end, Chem.BondType.DOUBLE)
        elif kind == "3":
            rw.AddBond(begin, end, Chem.BondType.TRIPLE)
        elif kind == "nc":
            continue
        else:
            raise ValueError("Unsupported MOL2 bond type {!r}".format(kind))
    mol = rw.GetMol()
    for begin, end in aromatic_pairs:
        mol.GetAtomWithIdx(begin).SetIsAromatic(True)
        mol.GetAtomWithIdx(end).SetIsAromatic(True)
    conf = Chem.Conformer(len(coordinates))
    for index, xyz in enumerate(coordinates):
        conf.SetAtomPosition(index, xyz)
    mol.AddConformer(conf, assignId=True)
    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        raise ValueError("RDKit could not sanitize MOL2 molecule {}: {}".format(path, exc)) from exc
    return mol


def parse_ligand(path, *, chain_id="", model_index=0):
    if Path(path).suffix.lower() == ".mol2":
        return Molecule(read_mol2(path), chain_id, has_bond_orders=True)
    return Molecule(read_pdb(path, chain_id=chain_id, model_index=model_index), chain_id)


def iter_atoms(mol):
    return iter(mol.atoms)


def residue_atoms(residue):
    return iter(residue.atoms)


def get_rings(mol):
    Chem = _chem()
    Chem.SetAromaticity(mol.mol)
    rings = []
    for ring in mol.mol.GetRingInfo().AtomRings():
        if all(mol.mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            rings.append(tuple(ring))
            continue

        if mol.has_bond_orders:
            continue

        # PDB normally has no bond orders. For planar 5–7 member rings, use
        # observed ring geometry as a documented fallback for aromaticity.
        if len(ring) not in (5, 6, 7):
            continue
        atoms = [mol.mol.GetAtomWithIdx(i) for i in ring]
        if any(atom.GetAtomicNum() not in (6, 7, 8, 16) for atom in atoms):
            continue
        xyz = np.array([mol.atoms[i]._point() for i in ring])
        centered = xyz - xyz.mean(axis=0)
        _, singular, _ = np.linalg.svd(centered, full_matrices=False)
        if len(singular) < 3 or singular[-1] / max(singular[0], 1e-8) > 0.08:
            continue
        lengths = [
            float(np.linalg.norm(xyz[i] - xyz[(i + 1) % len(ring)]))
            for i in range(len(ring))
        ]
        if max(lengths) <= 1.48 and min(lengths) >= 1.20:
            rings.append(tuple(ring))
    return rings
