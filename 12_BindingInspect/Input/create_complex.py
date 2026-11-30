import pymol
from pymol import cmd
import os
import sys


RECEPTOR_FILE = "101D.mol2"         
LIGAND_SDF_FILE = "101D.sdf"        
OUTPUT_PREFIX = "complex_pose_"     
RECEPTOR_OBJECT_NAME = "receptor"   
LIGAND_OBJECT_NAME = "ligand"       
EXPECTED_POSES = 10                 



def split_sdf_file(sdf_file, output_prefix):
    """Splits a multi-pose SDF file into individual SDF files in the current directory."""
    sdf_content = []
    current_sdf = []
    pose_count = 0
    
    with open(sdf_file, 'r') as f:
        for line in f:
            current_sdf.append(line)
            if line.strip() == '$$$$':
                sdf_content.append(''.join(current_sdf))
                current_sdf = []
                pose_count += 1
    
    if current_sdf:  
        sdf_content.append(''.join(current_sdf))
        pose_count += 1
    
    sdf_files = []
    for i, sdf_data in enumerate(sdf_content, 1):
        output_sdf = f"{output_prefix}{i}.sdf"
        with open(output_sdf, 'w') as f:
            f.write(sdf_data)
        sdf_files.append(output_sdf)
    
    print(f"Split {sdf_file} into {pose_count} individual SDF files")
    return sdf_files, pose_count


def create_complexes():
    """Splits SDF, loads receptor and ligand poses, combines them, and saves PDBs."""

    if not os.path.exists(RECEPTOR_FILE):
        print(f"Error: Receptor file not found: {RECEPTOR_FILE}")
        sys.exit(1)
    if not os.path.exists(LIGAND_SDF_FILE):
        print(f"Error: Ligand SDF file not found: {LIGAND_SDF_FILE}")
        sys.exit(1)

    print("-" * 30)
    print("Starting PyMOL Complex Generation")
    print(f"Receptor: {RECEPTOR_FILE}")
    print(f"Ligands: {LIGAND_SDF_FILE}")
    print("-" * 30)

    print(f"Splitting {LIGAND_SDF_FILE} into individual SDF files...")
    sdf_files, num_poses = split_sdf_file(LIGAND_SDF_FILE, OUTPUT_PREFIX)
    
    if num_poses == 0:
        print(f"Error: No ligand poses found in {LIGAND_SDF_FILE}. Check the file format.")
        sys.exit(1)
    
    if num_poses != EXPECTED_POSES:
        print(f"Warning: Expected {EXPECTED_POSES} poses, but found {num_poses}.")

    try:
        cmd.get_version()
        print("PyMOL session already active.")
    except AttributeError:
        print("Launching PyMOL backend...")
        pymol.finish_launching(['pymol', '-qc'])

    print(f"Loading receptor '{RECEPTOR_FILE}' as object '{RECEPTOR_OBJECT_NAME}'...")
    cmd.load(RECEPTOR_FILE, RECEPTOR_OBJECT_NAME)

    for i, sdf_file in enumerate(sdf_files, 1):
        pose_num = i
        complex_name = f"temp_complex_{pose_num}"
        output_pdb_file = f"{OUTPUT_PREFIX}{pose_num}.pdb"

        print(f"\nProcessing Pose {pose_num}/{num_poses}:")

        print(f"  Loading ligand '{sdf_file}' as object '{LIGAND_OBJECT_NAME}'...")
        cmd.load(sdf_file, LIGAND_OBJECT_NAME)

        atom_count = cmd.count_atoms(LIGAND_OBJECT_NAME)
        if atom_count == 0:
            print(f"  Error: No atoms found in ligand pose {pose_num} ({sdf_file}). Skipping...")
            cmd.delete(LIGAND_OBJECT_NAME)
            continue

        print(f"  Creating complex object '{complex_name}'...")
        cmd.create(complex_name, f"{RECEPTOR_OBJECT_NAME} or {LIGAND_OBJECT_NAME}")

        print(f"  Saving complex to '{output_pdb_file}'...")
        cmd.save(output_pdb_file, complex_name)

        cmd.delete(complex_name)
        cmd.delete(LIGAND_OBJECT_NAME)

    print("\nCleaning up loaded objects...")
    cmd.delete(RECEPTOR_OBJECT_NAME)

    print("-" * 30)
    print("Script finished successfully.")
    print(f"Generated PDB files: {OUTPUT_PREFIX}1.pdb to {OUTPUT_PREFIX}{num_poses}.pdb")
    print(f"Generated SDF files: {OUTPUT_PREFIX}1.sdf to {OUTPUT_PREFIX}{num_poses}.sdf")
    print("SDF files have been retained in the current directory.")
    print("-" * 30)

if __name__ == '__main__':
    create_complexes()