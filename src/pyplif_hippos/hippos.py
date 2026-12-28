#!/usr/bin/env python

from __future__ import print_function

import sys
from time import time
from typing import Type, List, Tuple, Dict

from initialize.parse_conf import ParseConfig
from parse_mol import (
    enumerate_ligand_files,
    enumerate_ligand_file_list,
)
from ifp_processing import (
    Residue,
    get_direct_bitstring,
)
from pyplif_hippos.rdkit_direct import parse_ligand as parse_rdkit_ligand
from pyplif_hippos.rdkit_direct import parse_protein as parse_rdkit_protein
from similarity import count_abcdp, how_similar
from observer import setup_dict, do_task


def collect_ligand(ligand_pose: List[str], config: Type[ParseConfig]) -> None:
    """Process file ligand names and add it to ligand_pose

    Parameters
    ----------
    ligand_pose : List[str]
        list consisting ligand file names
    config : ParseConfig
        ParseConfig object which contain configuration data
    """

    ligand_files = config.ligand_files
    if ligand_files:
        enumerate_ligand_files(ligand_pose, ligand_files)
    if config.ligand_list:
        multiple_ligand_list = config.ligand_list
        enumerate_ligand_file_list(ligand_pose, multiple_ligand_list)
    if config.multiple_ligand_list:
        multiple_ligand_list = config.multiple_ligand_list
        enumerate_ligand_file_list(ligand_pose, multiple_ligand_list)
        


def process_input_to_bitstring(
    config: Type[ParseConfig],
) -> Tuple[List[str], List[str], Dict[str, Type[Residue]]]:
    """Using provided configuration generate ligand_pose, scorelist, and bitstrings

    Parameters
    ----------
    config : ParseConfig
        ParseConfig object which contain configuration data

    Returns
    -------
    ligand_pose, scorelist, bitstrings: Tuple[List[str], List[str], Dict[str, Type[Residue]]]
        Generate ligand_pose, scorelist, and bitstrings
    """

    ligand_pose = []
    scorelist = []

    if not config.direct_ifp:
        raise ValueError("This branch supports direct_ifp only")
    if config.complex_list:
        raise ValueError("complex_list is not supported; use protein + ligand_files")
    collect_ligand(ligand_pose, config)
    if not ligand_pose:
        raise ValueError("No ligand MOL2 files were found")
    if config.protein_chain is None:
        raise ValueError("RDKit direct IFP requires protein_chain in the config")
    if not config.protein.lower().endswith(".pdb"):
        raise ValueError("RDKit direct IFP requires a PDB protein input")
    if any(not filename.lower().endswith(".mol2") for filename in ligand_pose):
        raise ValueError("RDKit direct IFP requires MOL2 ligand inputs")
    protein_mol = parse_rdkit_protein(
        config.protein,
        chain_id=config.protein_chain,
        model_index=config.model_index,
        altloc_id=config.altloc_id,
    )
    ligand_mol_list = [parse_rdkit_ligand(filename) for filename in ligand_pose]
    bitstrings = get_direct_bitstring(protein_mol, ligand_mol_list, config)
    if config.similarity_coef:
        references = config.full_ref if config.output_mode["full"] else config.full_nobb_ref
        if not references:
            option = "full_ref" if config.output_mode["full"] else "full_nobb_ref"
            raise ValueError("similarity_coef requires at least one {} fingerprint".format(option))
        expected_length = 10 * len(config.residue_name)
        for reference in references:
            if len(reference) != expected_length:
                raise ValueError(
                    "reference fingerprint has {} bits; this run requires {} bits "
                    "(10 per selected residue)".format(len(reference), expected_length)
                )
    scorelist = [""] * len(ligand_pose)

    return ligand_pose, scorelist, bitstrings


def main():
    x = time()
    config = ParseConfig()
    config.parse_config()

    for mode in config.output_mode:
        if config.output_mode[mode]:
            setup_dict[mode](config)

    setup_dict["logfile"](config)
    if config.similarity_coef:
        setup_dict["similarity"](config)

    ligand_pose, scorelist, bitstrings = process_input_to_bitstring(config)

    do_task("initial_information", config, ligand_pose)

    # Iterate through pose and write the ligand+pose, docking score,
    # similarity coef, bitstring
    for pose, (ligand_name, score) in enumerate(zip(ligand_pose, scorelist)):
        ligand_name = ligand_name.replace(" ", "_").ljust(16)
        score = score.ljust(9)
        full_bits = nobb_bits = ""

        # Concatenate bitstring from every residue, then write to their respective
        # output file
        for resname in config.residue_name:
            residue = bitstrings[resname]
            if config.output_mode["full"]:
                full_res_bit = residue.full_bits_list[pose].to01()
                full_bits += full_res_bit

            if config.output_mode["full_nobb"]:
                nobb_res_bit = residue.full_nobb_list[pose].to01()
                nobb_bits += nobb_res_bit

        all_bits = (full_bits, nobb_bits)
        do_task("write_bitstrings", ligand_name, score, all_bits)

        # If similarity coef requested => calculate abcd and p
        if config.similarity_coef:
            abcdp_list = []
            coefficient = []
            if config.output_mode["full"]:
                for full in config.full_ref:
                    abcdp_list.append(count_abcdp(full, full_bits))
            elif config.output_mode["full_nobb"]:
                for nobb in config.full_nobb_ref:
                    abcdp_list.append(count_abcdp(nobb, nobb_bits))
            else:
                raise ValueError("similarity requires full or full_nobb output_mode")
            for sim_coef in config.similarity_coef:
                for abcdp in abcdp_list:
                    similarity_value = how_similar(abcdp, sim_coef)
                    try:
                        coefficient.append("%.3f" % similarity_value)
                    except TypeError:
                        coefficient.append("%s" % similarity_value)
                        bitstring_error = (
                            "It appears that one of the target or reference bitstring is zero,\n"
                            "Check the ligand pose that generate 'NA' value."
                        )
                        do_task("bitstring_error", bitstring_error)
            do_task("write_similarity", ligand_name, coefficient)

    y = time()
    total_time = y - x
    print("Total time taken %.3f s." % total_time)
    do_task("write_time", total_time)
    do_task("close_files")


if __name__ == "__main__":
    main()
