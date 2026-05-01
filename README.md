# Arginine Alpha-Helix Neighborhood Analysis

## Analysis Results
![Arginine Helix Plot](ss_profile_HHH_for_arg_with_valid_runs.png)

## Technical Methodology
- **Vectors:** Calculated from sidechain Centroid to C-alpha ($v1 = CA - Centroid$).
- **Math:** Uses a 3D signed angle calculation relative to the backbone helix axis ($CA_{prev} \to CA_{Arg}$).
- **Classification:** Neighborhoods are categorized based on the size of the predecessor ($i-1$) residue.

## Reproduction
To reproduce the analysis from the raw 50K_pdbs.tar.gz file:
```bash
snakemake --cores all ss_profile_HHH_for_arg_with_valid_runs.png
