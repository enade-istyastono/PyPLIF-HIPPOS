"""File-list helpers used by the direct IFP command."""

import glob
import re


def _natural_number(path):
    digits = re.sub(r"\D", "", path)
    return int(digits) if digits else 0


def enumerate_ligand_files(ligand_pose, ligand_files):
    """Expand ligand filename patterns and append matches in numeric order."""
    matches = []
    for pattern in ligand_files:
        matches.extend(glob.glob(pattern))
    ligand_pose.extend(sorted(matches, key=_natural_number))


def enumerate_ligand_file_list(ligand_pose, ligand_file_list):
    """Read filename patterns from list files and append sorted matches."""
    matches = []
    for list_file in ligand_file_list:
        with open(list_file, "r") as handle:
            for line in handle:
                pattern = line.strip()
                if pattern:
                    matches.extend(glob.glob(pattern))
    ligand_pose.extend(sorted(matches, key=_natural_number))
