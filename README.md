cat <<EOF > README.md
# Arginine Helix Neighborhood Analysis

## Resulting Plot
![XRX Helix Plot](ss_profile_HHH_for_arg_with_valid_runs.png)

## Reproduction Command
To reproduce the analysis from a raw 50K_pdbs.tar.gz file, run:
\`\`\`bash
snakemake --cores all ss_profile_HHH_for_arg_with_valid_runs.png
\`\`\`

## Metadata
The list of PDB IDs used for this plot is in metadata/pdb_names_used.txt.
EOF
