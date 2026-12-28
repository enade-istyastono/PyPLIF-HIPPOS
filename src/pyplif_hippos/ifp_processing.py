import numpy as np
from bitarray import bitarray

from pyplif_hippos import rdkit_direct
from PARAMETERS import (
    HYDROPHOBIC,
    AROMATIC_F2F,
    AROMATIC_E2F,
    HBOND,
    ELECTROSTATIC,
    HBOND_ANGLE,
    CATION_PI,
    HALOGEN_BOND,
    HALOGEN_AXD_ANGLE,
    HALOGEN_XAR_ANGLE,
    AROMATIC_F2F_PLANE_ANGLE,
    AROMATIC_F2F_NORMAL_ANGLE,
    AROMATIC_E2F_PLANE_ANGLE,
    AROMATIC_E2F_NORMAL_ANGLE,
    AROMATIC_E2F_INTERSECT_RADIUS,
    PI_CATION_ANGLE,
)


PROLIF_HYDROPHOBIC = (
    "[c,s,Br,I,S&H0&v2,$([C;X2H0R0,X3H1R0,X4H2R0,X3H0,X4H1,X4H0]);+0;"
    "!$([#6]~[#7,#8,#9])]"
)
PROLIF_DONOR = "[$([O,S,#7;+0]),$([Nv4+1]),$([n+]c[nH])]-[H]"
PROLIF_ACCEPTOR = (
    "[$([N&!$([NX3]-*=[O,N,P,S])&!$([ND2v3^2+0;H1,r5]-[CD4v4H1^3]-[CD2^2+0]=O)"
    "&!$([NX3]-[a])&!$([Nv4+1])&!$(N=C(-[C,N])-N)])"
    ",$([n+0&!X3&!$([n&r5]:[n&+r5])])"
    ",$([O&!$([OX2](C)C=O)&!$(O(~a)~a)&!$(O=N-*)&!$([O-]-N=O)])"
    ",$([o+0])"
    ",$([F&$(F-[#6])&!$(F-[#6][F,Cl,Br,I])])]"
)
PROLIF_CATION = "[+{1-}!$(*~[*-{1-}]),$([NX3&!$([NX3]-O)]-[C]=[NX3+])]"
PROLIF_ANION = "[-{1-}!$(*~[*+{1-}]),$(O=[C,S,P]-[O-])]"


def get_direct_bitstring(protein_mol, ligand_mol_list, hippos_config):
    custom_settings = dict(
        backbone=hippos_config.use_backbone,
        output_mode=hippos_config.output_mode,
        res_weight=hippos_config.res_weight,
    )
    residue_obj = {
        name: Residue(protein_mol, name, num, custom_settings)
        for name, num in zip(hippos_config.residue_name, hippos_config.residue_number)
    }
    ligand_atom_groups = [assign_atoms(ligand) for ligand in ligand_mol_list]
    for name in hippos_config.residue_name:
        residue_obj[name].calculateDirectIFP(ligand_mol_list, ligand_atom_groups)
    return residue_obj


def assign_atoms(ligand):
    hydrophobic, h_donor, h_accept, positive, negative, h_donorh, halogen = [], [], [], [], [], [], []
    rings = rdkit_direct.get_rings(ligand)
    for atom in rdkit_direct.iter_atoms(ligand):
        if atom.MatchesSMARTS(PROLIF_HYDROPHOBIC):
            hydrophobic.append(atom.GetId())
        if atom.MatchesSMARTS(PROLIF_DONOR):
            h_donor.append(atom.GetId())
            h_donorh.append(
                [hydrogen.GetId() for hydrogen in rdkit_direct.iter_atoms(ligand)
                 if atom.IsConnected(hydrogen)]
            )
        if atom.MatchesSMARTS(PROLIF_ACCEPTOR):
            h_accept.append(atom.GetId())
        if atom.MatchesSMARTS(PROLIF_CATION):
            positive.append(atom.GetId())
        if atom.MatchesSMARTS(PROLIF_ANION):
            negative.append(atom.GetId())
        if atom.GetAtomicNum() in (17, 35, 53, 85):
            halogen.append(atom.GetId())
    return {
        "hydrophobic": hydrophobic,
        "h_donor": h_donor,
        "h_accept": h_accept,
        "positive": positive,
        "negative": negative,
        "rings": rings,
        "h_donorh": h_donorh,
        "halogen": halogen,
    }


class ResidueData:
    hydrophobic = {
        "ALA": {"id": [4]}, "CYS": {"id": [4]}, "ASP": {"id": [4]},
        "GLU": {"id": [4, 5]}, "PHE": {"id": [4, 5, 6, 7, 8, 9, 10]},
        "GLY": {"id": []}, "HIS": {"id": [4, 5, 7, 9]},
        "ILE": {"id": [4, 5, 6, 7]}, "LYS": {"id": [4, 5, 6]},
        "LEU": {"id": [4, 5, 6, 7]}, "MET": {"id": [4, 5, 7]},
        "ASN": {"id": [4]}, "PRO": {"id": [4, 5, 6]},
        "GLN": {"id": [4, 5]}, "ARG": {"id": [4, 5]},
        "THR": {"id": [6]}, "VAL": {"id": [4, 5, 6]},
        "TRP": {"id": [4, 5, 6, 7, 9, 10, 11, 12, 13]},
        "TYR": {"id": [4, 5, 6, 7, 8, 9, 10]},
    }

    aromatic = {
        "PHE": {
            "id": [5, 6, 7, 8, 9, 10],
        },
        "HIS": {"id": [5, 6, 7, 8, 9]},
        "TRP": {"id": [5, 6, 7, 8, 9, 10, 11, 12, 13]},
        "TYR": {"id": [5, 6, 7, 8, 9, 10]},
    }

    h_donor = {
        "CYS": {"id": [5]}, "HIS": {"id": [6]}, "LYS": {"id": [8]},
        "ASN": {"id": [7]}, "GLN": {"id": [8]}, "ARG": {"id": [7, 9, 10]},
        "SER": {"id": [5]}, "THR": {"id": [5]}, "TRP": {"id": [8]},
        "TYR": {"id": [11]},
    }

    h_donorh = {
        "CYS": {"id": [[1]]},
        "HIS": {"id": [[1]]},
        "LYS": {"id": [[1, 2, 3]]},
        "ASN": {"id": [[1, 2]]},
        "GLN": {"id": [[1, 2]]},
        "ARG": {"id": [[1], [2, 3], [4, 5]]},
        "SER": {"id": [[1]]},
        "THR": {"id": [[1]]},
        "TRP": {"id": [[1]]},
        "TYR": {"id": [[1]]},
    }

    h_accept = {
        "ASP": {"id": [6, 7]}, "GLU": {"id": [7, 8]}, "HIS": {"id": [9]},
        "ASN": {"id": [6]}, "GLN": {"id": [7]}, "SER": {"id": [5]},
        "THR": {"id": [5]}, "TYR": {"id": [11]},
    }

    positive = {
        "LYS": {"id": [8]}, "ARG": {"id": [7, 9, 10]}, "HIS": {"id": []},
    }

    negative = {
        "ASP": {"id": [6, 7]}, "GLU": {"id": [7, 8]},
    }

    interactionList = [
        hydrophobic,
        aromatic,
        h_donor,
        h_accept,
        positive,
        negative,
    ]

    interactionNames = [
        "hydrophobic",
        "aromatic",
        "h_donor",
        "h_accept",
        "positive",
        "negative",
    ]

    AAinteractionMatrix = {
        "ALA": (1, 0, 0, 0, 0, 0),
        "CYS": (1, 0, 1, 0, 0, 0),
        "ASP": (1, 0, 0, 1, 0, 1),
        "GLU": (1, 0, 0, 1, 0, 1),
        "PHE": (1, 1, 0, 0, 0, 0),
        "GLY": (0, 0, 0, 0, 0, 0),
        "HIS": (1, 1, 1, 1, 1, 0),
        "ILE": (1, 0, 0, 0, 0, 0),
        "LYS": (1, 0, 1, 0, 1, 0),
        "LEU": (1, 0, 0, 0, 0, 0),
        "MET": (1, 0, 0, 0, 0, 0),
        "ASN": (1, 0, 1, 1, 0, 0),
        "PRO": (1, 0, 0, 0, 0, 0),
        "GLN": (1, 0, 1, 1, 0, 0),
        "ARG": (1, 0, 1, 0, 1, 0),
        "SER": (0, 0, 1, 1, 0, 0),
        "THR": (1, 0, 1, 1, 0, 0),
        "VAL": (1, 0, 0, 0, 0, 0),
        "TRP": (1, 1, 1, 0, 0, 0),
        "TYR": (1, 1, 1, 1, 0, 0),
    }

class Residue(ResidueData):
    """
    Class Residue

    To contain its own atom groups and bitstring for every pose
    """

    def __init__(self, protein, res_name, res_num, custom_settings):
        self.res_name = res_name
        self.AA_name = res_name[:3]
        self.res_num = res_num
        self.use_backbone = custom_settings["backbone"]
        if isinstance(protein, rdkit_direct.Molecule):
            self.residue = protein.GetResidueByNumber(res_num, self.AA_name)
        else:
            self.residue = protein.GetResidue(int(res_num) - 1)
        self.interactions = self.AAinteractionMatrix[self.AA_name]

        # Making atom index consistent by separating hydrogen and heavy atom
        self.heavyatoms = []
        self.hydrogens = []
        for atom in rdkit_direct.residue_atoms(self.residue):
            if atom.GetAtomicNum() == 1 and atom.IsPolarHydrogen():
                self.hydrogens.append(atom)
            else:
                self.heavyatoms.append(atom)

        output_mode = custom_settings["output_mode"]

        if output_mode["full"]:
            self.full = True
            self.full_bitstring = bitarray("0000000000")
        else:
            self.full = False

        if output_mode["full_nobb"]:
            self.full_nobb = True
            self.full_nobb_bitstring = bitarray("0000000000")
        else:
            self.full_nobb = False

        # --- Custom Residues ---
        # disulfide bridge
        if (self.AA_name == "CYS") and (len(self.hydrogens) < 2):
            self.interactions = (1, 0, 0, 0, 0, 0)
        
        # Unprotonated N in tryptophan
        if (self.AA_name == "TRP") and (len(self.hydrogens) == 1):
            self.interactions = (1, 1, 0, 0, 0, 0)

        # Classifying atoms into atom groups if interaction exist,
        # assign atom object as 'value' to interaction 'key'
        self.atomGroup = {}
        for i, exist in enumerate(self.interactions):
            if exist:
                atomIDs = self.interactionList[i][self.AA_name]["id"]
                interaction = self.interactionNames[i]
                self.atomGroup[interaction] = [self.heavyatoms[idx] for idx in atomIDs]

                if interaction == "h_donor":
                    h_donorh_list = self.h_donorh[self.AA_name]["id"]
                    self.atomGroup["h_donorh"] = []
                    for h_list in h_donorh_list:
                        if all(idx < len(self.hydrogens) for idx in h_list):
                            hydrogen = [self.hydrogens[idx] for idx in h_list]
                            self.atomGroup["h_donorh"].append(hydrogen)
                        else:
                            self.atomGroup["h_donorh"].append([])

        # Explicitly protonated histidine has two ring N-H groups and a
        # positively charged imidazolium ring; neutral histidine does not.
        if self.AA_name == "HIS" and len(self.heavyatoms) > 9:
            ring_nitrogens = [self.heavyatoms[6], self.heavyatoms[9]]
            if all(atom.IsHbondDonor() for atom in ring_nitrogens):
                self.atomGroup["positive"] = ring_nitrogens

        ring_ids = {
            "PHE": [[5, 6, 7, 8, 9, 10]],
            "TYR": [[5, 6, 7, 8, 9, 10]],
            "HIS": [[5, 6, 7, 8, 9]],
            "TRP": [[5, 6, 8, 9, 7], [7, 9, 11, 13, 12, 10]],
        }.get(self.AA_name, [])
        self.protein_pi_rings = [
            [self.heavyatoms[i] for i in ids]
            for ids in ring_ids if max(ids) < len(self.heavyatoms)
        ]

        self.res_weight = custom_settings["res_weight"]

    def setup_bitstring(self, pose_num):
        self.full_bits_list = (
            [self.full_bitstring.copy() for i in range(pose_num)] if self.full else []
        )
        self.full_nobb_list = (
            [self.full_nobb_bitstring.copy() for i in range(pose_num)]
            if self.full_nobb
            else []
        )

    @staticmethod
    def _set_bit(full, full_nobb, index):
        if full is not None:
            full[index] = True
        if full_nobb is not None:
            full_nobb[index] = True

    @staticmethod
    def _centroid(atoms):
        return np.mean([atom._point() for atom in atoms], axis=0)

    @classmethod
    def _ring_geometry(cls, atoms):
        xyz = np.asarray([atom._point() for atom in atoms], dtype=float)
        centroid = xyz.mean(axis=0)
        _, singular, vectors = np.linalg.svd(xyz - centroid, full_matrices=False)
        if len(singular) < 2 or singular[0] < 1e-8 or singular[1] < 1e-8:
            return centroid, None
        normal = vectors[-1]
        normal /= np.linalg.norm(normal)
        return centroid, normal

    @staticmethod
    def _acute_angle(vector1, vector2):
        denom = np.linalg.norm(vector1) * np.linalg.norm(vector2)
        if denom < 1e-8:
            return None
        cosine = np.clip(abs(np.dot(vector1, vector2) / denom), 0.0, 1.0)
        return float(np.degrees(np.arccos(cosine)))

    @classmethod
    def _pi_stacking_type(cls, ligand_atoms, protein_atoms):
        lig_centroid, lig_normal = cls._ring_geometry(ligand_atoms)
        prot_centroid, prot_normal = cls._ring_geometry(protein_atoms)
        if lig_normal is None or prot_normal is None:
            return None
        centroid_vector = prot_centroid - lig_centroid
        distance = float(np.linalg.norm(centroid_vector))
        if distance < 1e-8:
            return None
        plane_angle = cls._acute_angle(lig_normal, prot_normal)
        normal_angle = min(
            angle for angle in (
                cls._acute_angle(lig_normal, centroid_vector),
                cls._acute_angle(prot_normal, centroid_vector),
            ) if angle is not None
        )

        if (
            distance <= AROMATIC_F2F
            and AROMATIC_F2F_PLANE_ANGLE[0] <= plane_angle <= AROMATIC_F2F_PLANE_ANGLE[1]
            and AROMATIC_F2F_NORMAL_ANGLE[0] <= normal_angle <= AROMATIC_F2F_NORMAL_ANGLE[1]
        ):
            return 1

        if not (
            distance <= AROMATIC_E2F
            and AROMATIC_E2F_PLANE_ANGLE[0] <= plane_angle <= AROMATIC_E2F_PLANE_ANGLE[1]
            and AROMATIC_E2F_NORMAL_ANGLE[0] <= normal_angle <= AROMATIC_E2F_NORMAL_ANGLE[1]
        ):
            return None

        # ProLIF's T-shaped geometry check: plane intersection must pass
        # within 1.5 Å of at least one ring centroid.
        direction = np.cross(lig_normal, prot_normal)
        matrix = np.array((lig_normal, prot_normal, direction), dtype=float)
        if abs(float(np.linalg.det(matrix))) < 1e-8:
            return None
        offsets = np.array((np.dot(lig_normal, lig_centroid), np.dot(prot_normal, prot_centroid), 0.0))
        point = np.linalg.solve(matrix, offsets)
        direction /= np.linalg.norm(direction)
        point += direction * np.dot(lig_centroid - point, direction)
        intersection_distance = min(
            np.linalg.norm(point - lig_centroid), np.linalg.norm(point - prot_centroid)
        )
        return 2 if intersection_distance <= AROMATIC_E2F_INTERSECT_RADIUS else None

    def _protein_halogen_acceptors(self, include_backbone):
        backbone_n = self.heavyatoms[0] if self.heavyatoms else None
        backbone_o = self.heavyatoms[3] if len(self.heavyatoms) > 3 else None
        atoms_by_index = {atom.index: atom for atom in self.residue.atoms}
        acceptors = []
        for atom in self.residue.atoms:
            atomic_num = atom.GetAtomicNum()
            if atomic_num not in (7, 8, 15, 16, 34, 52) and not atom.atom.GetIsAromatic():
                continue
            if atom.atom.GetFormalCharge() > 0 or atom is backbone_n:
                continue
            neighbors = []
            for neighbor in atom.atom.GetNeighbors():
                if neighbor.GetIdx() not in atoms_by_index:
                    continue
                bond = atom.mol.GetBondBetweenAtoms(atom.index, neighbor.GetIdx())
                if bond is not None and bond.GetBondTypeAsDouble() == 3.0:
                    continue
                neighbors.append(atoms_by_index[neighbor.GetIdx()])
            if neighbors and (include_backbone or atom is not backbone_o):
                acceptors.append((atom, neighbors))
        return acceptors

    def calculateDirectIFP(self, ligands, ligand_atom_groups):
        """Calculate the 10-bit residue fingerprint using ProLIF-style rules."""
        self.setup_bitstring(len(ligands))
        for pose, (ligand, group) in enumerate(zip(ligands, ligand_atom_groups)):
            full = self.full_bits_list[pose] if self.full else None
            full_nobb = self.full_nobb_list[pose] if self.full_nobb else None
            h_donors = self.atomGroup.get("h_donor", [])
            h_donor_h = self.atomGroup.get("h_donorh", [])
            h_acceptors = self.atomGroup.get("h_accept", [])
            positive_atoms = self.atomGroup.get("positive", [])
            negative_atoms = self.atomGroup.get("negative", [])

            if group["hydrophobic"] and self.atomGroup.get("hydrophobic"):
                if any(
                    ligand.GetAtomById(lid).GetDistance(atom) <= HYDROPHOBIC
                    for lid in group["hydrophobic"] for atom in self.atomGroup["hydrophobic"]
                ):
                    self._set_bit(full, full_nobb, 0)

            if group["rings"] and self.protein_pi_rings:
                for ring in group["rings"]:
                    if len(ring) not in (5, 6):
                        continue
                    ring_atoms = [ligand.GetAtom(idx) for idx in ring]
                    for protein_ring in self.protein_pi_rings:
                        interaction_type = self._pi_stacking_type(ring_atoms, protein_ring)
                        if interaction_type is not None:
                            self._set_bit(full, full_nobb, interaction_type)
                            break
                    else:
                        continue
                    break

            # Protein donor -> ligand acceptor (bit 3); ligand donor -> protein acceptor (bit 4).
            if group["h_accept"]:
                for ligand_id in group["h_accept"]:
                    ligand_atom = ligand.GetAtomById(ligand_id)
                    matched = any(
                        ligand_atom.GetDistance(donor) <= HBOND
                        and any(HBOND_ANGLE[0] <= h.GetAngle(donor, ligand_atom) <= HBOND_ANGLE[1] for h in hlist)
                        for donor, hlist in zip(h_donors, h_donor_h)
                    )
                    if matched:
                        self._set_bit(full, full_nobb, 3)
                        break
            if group["h_donor"]:
                for ligand_id, hlist in zip(group["h_donor"], group["h_donorh"]):
                    ligand_atom = ligand.GetAtomById(ligand_id)
                    if any(
                        ligand_atom.GetDistance(acceptor) <= HBOND
                        and any(HBOND_ANGLE[0] <= ligand.GetAtomById(h).GetAngle(ligand_atom, acceptor) <= HBOND_ANGLE[1] for h in hlist)
                        for acceptor in h_acceptors
                    ):
                        self._set_bit(full, full_nobb, 4)
                        break

            if group["negative"] and positive_atoms and any(
                ligand.GetAtomById(lid).GetDistance(atom) <= ELECTROSTATIC
                for lid in group["negative"] for atom in positive_atoms
            ):
                self._set_bit(full, full_nobb, 5)
            if group["positive"] and negative_atoms and any(
                ligand.GetAtomById(lid).GetDistance(atom) <= ELECTROSTATIC
                for lid in group["positive"] for atom in negative_atoms
            ):
                self._set_bit(full, full_nobb, 6)

            # Cation–pi and pi–cation use ProLIF's 4.5 Å and 0–30° criteria.
            if group["positive"]:
                for protein_ring in self.protein_pi_rings:
                    centroid, normal = self._ring_geometry(protein_ring)
                    if normal is not None and any(
                        np.linalg.norm(ligand.GetAtomById(cation)._point() - centroid) <= CATION_PI
                        and self._acute_angle(normal, ligand.GetAtomById(cation)._point() - centroid)
                        <= PI_CATION_ANGLE[1]
                        for cation in group["positive"]
                    ):
                        self._set_bit(full, full_nobb, 7)
                        break
            if positive_atoms:
                for ring in group["rings"]:
                    if len(ring) not in (5, 6):
                        continue
                    ring_atoms = [ligand.GetAtom(i) for i in ring]
                    centroid, normal = self._ring_geometry(ring_atoms)
                    if normal is not None and any(
                        np.linalg.norm(atom._point() - centroid) <= CATION_PI
                        and self._acute_angle(normal, atom._point() - centroid) <= PI_CATION_ANGLE[1]
                        for atom in positive_atoms
                    ):
                        self._set_bit(full, full_nobb, 8)
                        break

            # ProLIF XBDonor geometry: X···A <= 3.5 Å, AXD 130–180°,
            # XAR 80–140°. A single bit records either directional case.
            include_backbone = self.full and self.use_backbone
            protein_acceptors = self._protein_halogen_acceptors(include_backbone)
            for halogen_id in group.get("halogen", []):
                halogen = ligand.GetAtomById(halogen_id)
                donors = [
                    neighbor.GetIdx()
                    for neighbor in ligand.mol.GetAtomWithIdx(halogen_id).GetNeighbors()
                    if neighbor.GetAtomicNum() in (6, 7, 14, 9, 17, 35, 53)
                ]
                for donor_id in donors:
                    donor = ligand.GetAtomById(donor_id)
                    for acceptor, acceptor_neighbors in protein_acceptors:
                        distance = halogen.GetDistance(acceptor)
                        if distance > HALOGEN_BOND:
                            continue
                        axd_angle = halogen.GetAngle(donor, acceptor)
                        if not HALOGEN_AXD_ANGLE[0] <= axd_angle <= HALOGEN_AXD_ANGLE[1]:
                            continue
                        if not any(
                            HALOGEN_XAR_ANGLE[0] <= acceptor.GetAngle(halogen, neighbor) <= HALOGEN_XAR_ANGLE[1]
                            for neighbor in acceptor_neighbors
                        ):
                            continue
                        backbone_o = self.heavyatoms[3] if len(self.heavyatoms) > 3 else None
                        if acceptor is backbone_o:
                            if full is not None:
                                full[9] = True
                        else:
                            self._set_bit(full, full_nobb, 9)
                        break
                    if (full is not None and full[9]) or (full_nobb is not None and full_nobb[9]):
                        break
                if (full is not None and full[9]) or (full_nobb is not None and full_nobb[9]):
                    break

            # Backbone contacts are included only in full, following legacy behavior.
            if full is not None and self.use_backbone and self.heavyatoms:
                if group["hydrophobic"] and len(self.heavyatoms) > 1 and any(
                    ligand.GetAtomById(i).GetDistance(self.heavyatoms[1]) <= HYDROPHOBIC
                    for i in group["hydrophobic"]
                ):
                    full[0] = True
                # Backbone N-H donor -> ligand acceptor.
                if self.AA_name != "PRO" and self.heavyatoms and self.hydrogens:
                    backbone_n = self.heavyatoms[0]
                    backbone_h = self.hydrogens[0]
                    if any(
                        ligand.GetAtomById(i).GetDistance(backbone_n) <= HBOND
                        and HBOND_ANGLE[0] <= backbone_h.GetAngle(backbone_n, ligand.GetAtomById(i)) <= HBOND_ANGLE[1]
                        for i in group["h_accept"]
                    ):
                        full[3] = True
                # Ligand N-H/O-H donor -> backbone carbonyl oxygen.
                if len(self.heavyatoms) > 3:
                    backbone_o = self.heavyatoms[3]
                    if any(
                        ligand.GetAtomById(lid).GetDistance(backbone_o) <= HBOND
                        and any(
                            HBOND_ANGLE[0] <= ligand.GetAtomById(h).GetAngle(ligand.GetAtomById(lid), backbone_o) <= HBOND_ANGLE[1]
                            for h in hlist
                        )
                        for lid, hlist in zip(group["h_donor"], group["h_donorh"])
                    ):
                        full[4] = True
