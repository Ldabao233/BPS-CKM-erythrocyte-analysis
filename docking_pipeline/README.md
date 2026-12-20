# Targeted Molecular Docking and Protein–Ligand Interaction Profiling

Reproducible Python pipeline for evaluating interactions between **11 NHANES personal care product (PCP) additives** and **8 shared CKM/CKD human protein targets**.

## Workflow Summary

1. **Ligand & Receptor Preparation + Redocking Validation (`01_prepare_and_validate.py`)**
   
   - Downloads 3D ligands from PubChem, audits pH 7.4 ionization states ($\text{p}K_a$), embeds 20 conformers via RDKit `ETKDGv3` (`seed=2026`), minimizes with `MMFF94s`, and converts to PDBQT via `Meeko`.
   - Downloads RCSB PDB structures (`AR: 2AM9`, `PPARG: 5YCP`, `NR3C1: 4UDC`, `THRA: 2H79`, `THRB: 3GWS`, `CYP1A1: 6DWN`, `PTGS1: 6Y3C`, `ALB: 2BXG` Sudlow site II), repairs missing atoms and `CAS -> CYS` via `PDBFixer`, protonates at pH 7.4 via `OpenMM` (`AMBER14`), and preserves the catalytic `Heme + Fe` cofactor (`CYP1A1`, `PTGS1`).
   - Validates binding-site accuracy by redocking co-crystallized reference ligands (including ovine COX-1 `1EQG` ibuprofen mapped onto human apo `6Y3C` via Kabsch superposition) and verifying symmetry-corrected `spyrmsd` Top-1 $\text{RMSD} \le 2.0\text{ \AA}$.

2. **3-Seed AutoDock Vina Docking & PLIP Analysis (`02_run_docking_and_plip.py`)**
   
   - Executes `AutoDock Vina v1.2.5` (`exhaustiveness = 32`, `num_modes = 20`, `energy_range = 5 kcal/mol`) across all 88 pollutant–target pairs (3 independent random seeds = 264 pollutant runs) plus native positive controls.
   - Computes 3-seed median Top-1 docking scores (`kcal/mol`) and characterizes non-covalent interactions (`PLIP`) on median-representative Top-1 docked complexes.

3. **Publication Visualization (`03_visualize_results.py`)**
   
   - Generates the 11 × 8 docking affinity heatmap (**Figure 2A**, 600 DPI PNG + vector PDF).
   - Renders representative 3D binding poses (`CYP1A1–TCC` with full bonded Heme porphyrin ring + Fe, `THRB–BPS`, `NR3C1–BPA`, `THRA–BPA`) via headless `PyMOL` ray tracing at 600 DPI (**Figure 2B**) alongside interactive `.pse` sessions.

## Target Structures & Reference Ligands

| Gene     | PDB ID | Reference Ligand        | Box Size (Å) | Notes                               |
|:-------- |:------:|:----------------------- |:------------:|:----------------------------------- |
| `AR`     | `2AM9` | Testosterone (`TES`)    | 22 × 22 × 22 | Native redocking                    |
| `PPARG`  | `5YCP` | Rosiglitazone (`BRL`)   | 24 × 24 × 24 | Expanded Y-shaped cavity            |
| `NR3C1`  | `4UDC` | Dexamethasone (`DEX`)   | 22 × 22 × 22 | Native redocking                    |
| `THRA`   | `2H79` | Triiodothyronine (`T3`) | 22 × 22 × 22 | `CAS -> CYS` repaired               |
| `THRB`   | `3GWS` | Triiodothyronine (`T3`) | 22 × 22 × 22 | Chain X, `CAS -> CYS` repaired      |
| `CYP1A1` | `6DWN` | Erlotinib (`AQ4`)       | 22 × 22 × 22 | Retains `Heme + Fe` cofactor        |
| `PTGS1`  | `6Y3C` | Ibuprofen (`1EQG`)      | 22 × 22 × 22 | Homodimer; cross-docking via `1EQG` |
| `ALB`    | `2BXG` | Ibuprofen (`IBP 2001`)  | 22 × 22 × 22 | Sudlow site II                      |

## Prerequisites & Usage

- **Python**: `>= 3.10` (`< 3.13` if using `pymol-open-source-whl`)
- **AutoDock Vina**: `v1.2.5` installed on `PATH` as `vina`, or set environment variable `VINA_EXE=/path/to/vina`

```bash
pip install -r requirements.txt

python 01_prepare_and_validate.py
python 02_run_docking_and_plip.py
python 03_visualize_results.py
```

All tables, docked PDBQTs/complexes, figures, and PyMOL `.pse` sessions are saved under `outputs/`.
