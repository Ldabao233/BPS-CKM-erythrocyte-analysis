import os
import shutil
from pathlib import Path

# Portable project directories (no hardcoded machine-specific paths)
BASE_DIR = Path(__file__).resolve().parent
WORK_DIR = BASE_DIR / "outputs"

DIRS = {
    "raw_pdb":   WORK_DIR / "raw_pdb",
    "ligands":   WORK_DIR / "ligands_pdbqt",
    "receptors": WORK_DIR / "receptors_pdbqt",
    "redocking": WORK_DIR / "redocking",
    "docking":   WORK_DIR / "production",
    "complexes": WORK_DIR / "complexes",
    "tables":    WORK_DIR / "tables",
    "figures":   WORK_DIR / "figures",
    "pymol":     WORK_DIR / "figures" / "pymol_3d",
}

# Resolve AutoDock Vina v1.2.5 binary via VINA_EXE env var or system PATH
VINA_EXE = os.environ.get("VINA_EXE") or shutil.which("vina") or "vina"

# Production AutoDock Vina parameters (Section 2.1.3)
VINA_EXHAUSTIVENESS = 32
VINA_NUM_MODES = 20
VINA_ENERGY_RANGE = 5
VINA_SEEDS = [2026, 2027, 2028]
PHYSIOLOGICAL_PH = 7.4
REDOCK_RMSD_THRESHOLD = 2.0  # Angstrom

# Color palette matching Figure 2A/2B
CLASS_COLORS = {
    "Bisphenols":           "#E64B35",
    "Parabens":             "#4DBBD5",
    "Benzophenones":        "#00A087",
    "Dichlorophenols":      "#3C5488",
    "Antimicrobial agents": "#7E6148",
}

# 11 NHANES PCP-related chemicals (PubChem CID, neutral SMILES, experimental pKa)
POLLUTANTS = [
    {"abbr": "BPA",     "name": "Bisphenol A",           "class": "Bisphenols",           "cid": 6623,  "pka": 9.60,  "smiles": "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1"},
    {"abbr": "BPS",     "name": "Bisphenol S",           "class": "Bisphenols",           "cid": 6626,  "pka": 8.00,  "smiles": "O=S(=O)(c1ccc(O)cc1)c1ccc(O)cc1"},
    {"abbr": "BPF",     "name": "Bisphenol F (4,4'-BPF)","class": "Bisphenols",           "cid": 12111, "pka": 9.84,  "smiles": "Oc1ccc(Cc2ccc(O)cc2)cc1"},
    {"abbr": "MeP",     "name": "Methylparaben",         "class": "Parabens",             "cid": 7456,  "pka": 8.40,  "smiles": "COC(=O)c1ccc(O)cc1"},
    {"abbr": "EtP",     "name": "Ethylparaben",          "class": "Parabens",             "cid": 8434,  "pka": 8.34,  "smiles": "CCOC(=O)c1ccc(O)cc1"},
    {"abbr": "PrP",     "name": "Propylparaben",         "class": "Parabens",             "cid": 7175,  "pka": 8.24,  "smiles": "CCCOC(=O)c1ccc(O)cc1"},
    {"abbr": "BuP",     "name": "Butylparaben",          "class": "Parabens",             "cid": 7184,  "pka": 8.24,  "smiles": "CCCCOC(=O)c1ccc(O)cc1"},
    {"abbr": "BP3",     "name": "Benzophenone-3",        "class": "Benzophenones",        "cid": 4632,  "pka": 7.56,  "smiles": "COc1ccc(C(=O)c2ccccc2)c(O)c1"},
    {"abbr": "2,4-DCP", "name": "2,4-Dichlorophenol",    "class": "Dichlorophenols",      "cid": 8449,  "pka": 7.89,  "smiles": "Oc1ccc(Cl)cc1Cl"},
    {"abbr": "2,5-DCP", "name": "2,5-Dichlorophenol",    "class": "Dichlorophenols",      "cid": 66,    "pka": 7.51,  "smiles": "Oc1cc(Cl)ccc1Cl"},
    {"abbr": "TCC",     "name": "Triclocarban",          "class": "Antimicrobial agents", "cid": 7547,  "pka": 12.70, "smiles": "O=C(Nc1ccc(Cl)cc1)Nc1ccc(Cl)c(Cl)c1"},
]

# 8 selected human target structures from RCSB PDB (+ 1EQG reference for PTGS1 cross-docking)
TARGETS = [
    {"id": "AR",     "pdb": "2AM9", "chains": ["A"],      "lig_res": "TES",     "lig_chain": "A", "lig_rseq": None, "ref_name": "Testosterone",     "ref_smiles": "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]43C)[C@@H]1CC[C@@H]2O", "box": 22.0, "keep_hem": False},
    {"id": "PPARG",  "pdb": "5YCP", "chains": ["A"],      "lig_res": "BRL",     "lig_chain": "A", "lig_rseq": None, "ref_name": "Rosiglitazone",    "ref_smiles": "CN(CCOc1ccc(CC2SC(=O)NC2=O)cc1)c1ccccn1",                        "box": 24.0, "keep_hem": False},
    {"id": "NR3C1",  "pdb": "4UDC", "chains": ["A"],      "lig_res": "DEX",     "lig_chain": "A", "lig_rseq": None, "ref_name": "Dexamethasone",    "ref_smiles": "C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO", "box": 22.0, "keep_hem": False},
    {"id": "THRA",   "pdb": "2H79", "chains": ["A"],      "lig_res": "T3",      "lig_chain": "A", "lig_rseq": None, "ref_name": "Triiodothyronine", "ref_smiles": "[NH3+][C@@H](Cc1cc(I)c(Oc2ccc(O)c(I)c2)c(I)c1)C(=O)[O-]",        "box": 22.0, "keep_hem": False},
    {"id": "THRB",   "pdb": "3GWS", "chains": ["X"],      "lig_res": "T3",      "lig_chain": "X", "lig_rseq": None, "ref_name": "Triiodothyronine", "ref_smiles": "[NH3+][C@@H](Cc1cc(I)c(Oc2ccc(O)c(I)c2)c(I)c1)C(=O)[O-]",        "box": 22.0, "keep_hem": False},
    {"id": "CYP1A1", "pdb": "6DWN", "chains": ["A"],      "lig_res": "AQ4",     "lig_chain": "A", "lig_rseq": None, "ref_name": "Erlotinib",        "ref_smiles": "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",                       "box": 22.0, "keep_hem": True},
    {"id": "PTGS1",  "pdb": "6Y3C", "chains": ["A", "B"], "lig_res": "MAP_IBP", "lig_chain": "A", "lig_rseq": None, "ref_name": "Ibuprofen (1EQG)", "ref_smiles": "CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1",                              "box": 22.0, "keep_hem": True},
    {"id": "ALB",    "pdb": "2BXG", "chains": ["A"],      "lig_res": "IBP",     "lig_chain": "A", "lig_rseq": 2001, "ref_name": "Ibuprofen",        "ref_smiles": "CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1",                              "box": 22.0, "keep_hem": False},
]

# Four representative complexes highlighted in Figure 2B
REPRESENTATIVE_COMPLEXES = [
    ("CYP1A1", "TCC"),
    ("THRB",   "BPS"),
    ("NR3C1",  "BPA"),
    ("THRA",   "BPA"),
]


def ensure_dirs() -> None:
    """Create all pipeline output directories if they do not exist."""
    for path in DIRS.values():
        path.mkdir(parents=True, exist_ok=True)
