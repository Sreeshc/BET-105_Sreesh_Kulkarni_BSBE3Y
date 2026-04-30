import os
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
import warnings

warnings.filterwarnings('ignore')

# Professor's exact categories
SIZE_MAP = {
    'GLY':'Tiny', 'ALA':'Tiny',
    'VAL':'Small', 'PRO':'Small', 'SER':'Small', 'THR':'Small', 'CYS':'Small',
    'LEU':'Intermediate', 'ILE':'Intermediate', 'ASN':'Intermediate',
    'LYS':'Large', 'GLU':'Large', 'MET':'Large', 'GLN':'Large', 'HIS':'Large',
    'ARG':'Bulky', 'PHE':'Bulky', 'TYR':'Bulky', 'TRP':'Bulky'
}

def get_centroid(residue):
    """Calculates sidechain centroid (excludes backbone N, CA, C, O)."""
    atoms = [atom.get_coord() for atom in residue if atom.get_name() not in ['N', 'CA', 'C', 'O']]
    return np.mean(atoms, axis=0) if atoms else residue['CA'].get_coord()

def get_signed_angle(v1, v2, normal):
    """Calculates signed angle between v1 and v2 around a normal axis."""
    cos_theta = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    angle = np.degrees(np.arccos(np.clip(cos_theta, -1.0, 1.0)))
    cross = np.cross(v1, v2)
    if np.dot(cross, normal) < 0: angle = -angle
    return angle

def process_data():
    parser = PDBParser()
    results = []
    used_pdbs = set()
    
    stride_files = [f for f in os.listdir('stride_output') if f.endswith('.stride')]
    
    for s_file in stride_files:
        pdb_id = s_file.split('.')[0]
        pdb_path = f"unzipped_pdbs/pdbs/{pdb_id}.pdb"
        if not os.path.exists(pdb_path): continue
        stride_path = f"stride_output/{s_file}"
        if os.path.getsize(stride_path) == 0:
            continue  # Skip files that failed STRIDE

        #Read STRIDE to find HHH motifs
        ss_list = []
        with open(stride_path, 'r') as f:
            for line in f:
                if line.startswith('ASG'):
                    ss_list.append({'res': line[5:8].strip(), 'ss': line[24:25]})

        if len(ss_list) < 3: continue

        try:
            structure = parser.get_structure(pdb_id, pdb_path)
            model = structure[0]
            chain = list(model.get_chains())[0]
            res_list = list(chain.get_residues())

            for i in range(1, len(ss_list) - 1):
                # Central Arginine in a Helix-Helix-Helix triplet
                if ss_list[i]['res'] == 'ARG' and all(res['ss'] == 'H' for res in ss_list[i-1:i+2]):
                    # Neighbor (X) and Arginine (R)
                    r_prev, r_curr = res_list[i-1], res_list[i]
                    
                    v_prev = get_centroid(r_prev) - r_prev['CA'].get_coord()
                    v_curr = get_centroid(r_curr) - r_curr['CA'].get_coord()
                    normal = r_curr['CA'].get_coord() - r_prev['CA'].get_coord()
                    
                    angle = get_signed_angle(v_prev, v_curr, normal)
                    size = SIZE_MAP.get(r_prev.get_resname(), 'Unknown')
                    
                    if size != 'Unknown':
                        results.append([pdb_id, size, angle])
                        used_pdbs.add(pdb_id)
        except: continue

    pd.DataFrame(results, columns=['pdb_id', 'size', 'angle']).to_csv('data/tripeptide_angles.csv', index=False)
    with open('metadata/pdb_names_used.txt', 'w') as f:
        f.write("\n".join(sorted(list(used_pdbs))))

if __name__ == "__main__":
    process_data()
