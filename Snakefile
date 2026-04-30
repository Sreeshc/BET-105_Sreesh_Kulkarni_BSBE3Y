import os
import subprocess

TAR_FILE = "50K_pdbs.tar.gz"

# Dynamic ID Detection: This peeks inside the tarball before extracting
if os.path.exists(TAR_FILE):
    # Get filenames, filter for .pdb.gz, and strip extensions
    raw_list = subprocess.getoutput(f"tar -tf {TAR_FILE} | grep '.pdb.gz'").splitlines()
    ALL_IDS = [os.path.basename(f).split('.')[0] for f in raw_list]
    
    # TESTING TOGGLE: Only take the first 5 if 'test=True' is passed
    if config.get("test"):
        PDB_IDS = ALL_IDS[:5]
        print(f"--- TEST MODE: Processing {len(PDB_IDS)} files ---")
    else:
        PDB_IDS = ALL_IDS
else:
    PDB_IDS = []


rule all:
    input: "ss_profile_HHH_for_arg_with_valid_runs.png"

rule extract_pdb:
    input:
        TAR_FILE
    output:
        "unzipped_pdbs/pdbs/{pdb}.pdb"
    shell:
        """
        mkdir -p unzipped_pdbs/pdbs
        tar -xf {input} --wildcards '*/{wildcards.pdb}.pdb.gz' -O | gunzip > {output}
        """

rule run_stride:
    input:
        "unzipped_pdbs/pdbs/{pdb}.pdb"
    output:
        "stride_output/{pdb}.stride"
    shell:
        # The '|| touch {output}' means: if STRIDE fails, create an empty file anyway.
        # This keeps Snakemake happy and allows the pipeline to continue.
        "stride {input} > {output} || touch {output}"

rule calculate_geometry:
    input: expand("stride_output/{pdb}.stride", pdb=PDB_IDS)
    output: 
        csv = "data/tripeptide_angles.csv",
        txt = "metadata/pdb_names_used.txt"
    shell: "python3 scripts/calculate_geometry.py"

rule generate_plot:
    input: "data/tripeptide_angles.csv"
    output: "ss_profile_HHH_for_arg_with_valid_runs.png"
    shell: "python3 scripts/plot_angles.py"
