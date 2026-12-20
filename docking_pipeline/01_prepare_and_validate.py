"""Step 1: Prepare 11 ligands (PubChem/RDKit/MMFF94s/Meeko), 8 receptors (PDBFixer/OpenMM), and validate redocking (spyrmsd)."""

import io
import json
import re
import subprocess
from pathlib import Path

import meeko
import numpy as np
import pandas as pd
import pdbfixer
import requests
from meeko import MoleculePreparation, PDBQTWriterLegacy, RDKitMolCreate
from openmm import app
from rdkit import Chem
from rdkit.Chem import AllChem
from spyrmsd import rmsd as spy_rmsd
from spyrmsd.molecule import Molecule as SpyMolecule

from config import DIRS, PHYSIOLOGICAL_PH, POLLUTANTS, REDOCK_RMSD_THRESHOLD, TARGETS, VINA_EXE, ensure_dirs

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Mozilla/5.0"})


def download_file(url: str, dest: Path) -> Path:
    """Download a text/structure file once and cache it locally."""
    if not dest.exists() or dest.stat().st_size < 100:
        resp = SESSION.get(url, timeout=60)
        resp.raise_for_status()
        dest.write_text(resp.text, encoding="utf-8")
    return dest


def prepare_ligand(smiles: str, name: str, out_pdbqt: Path, seed: int = 2026) -> dict:
    """Generate 20 ETKDGv3 conformers, minimize with MMFF94s, and export lowest-energy Meeko PDBQT."""
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, f"Invalid SMILES for {name}: {smiles}"
    mol_h = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useSmallRingTorsions = True
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=20, params=params))

    has_mmff = AllChem.MMFFHasAllMoleculeParams(mol_h)
    best_cid, best_energy, converged = cids[0], float("inf"), 0
    for cid in cids:
        if has_mmff:
            props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
            ff = AllChem.MMFFGetMoleculeForceField(mol_h, props, confId=cid)
        else:
            ff = AllChem.UFFGetMoleculeForceField(mol_h, confId=cid)
        if ff.Minimize(maxIts=1000) == 0:
            converged += 1
        energy = ff.CalcEnergy()
        if energy < best_energy:
            best_cid, best_energy = cid, energy

    prep = MoleculePreparation()
    molsetups = prep.prepare(Chem.Mol(mol_h, False, best_cid))
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(molsetups[0])
    assert is_ok, f"Meeko failed for {name}: {err}"
    out_pdbqt.write_text(pdbqt_str, encoding="utf-8")

    return {"confs_converged": converged, "min_energy": round(best_energy, 3)}


def build_6y3c_homodimer(lines_6y3c: list[str]) -> list[str]:
    """Generate the biological homodimer (Chains A + B) of human PTGS1 (6Y3C) from REMARK 350 BIOMT2."""
    rot = np.array([[-0.5, 0.866025, 0.0], [0.866025, 0.5, 0.0], [0.0, 0.0, -1.0]])
    trans = np.array([0.0, 0.0, -34.41333])
    chain_a, chain_b = [], []
    for ln in lines_6y3c:
        if ln.startswith("ATOM  ") and ln[21].strip() == "A" and ln[16] in (" ", "A"):
            clean = ln[:16] + " " + ln[17:]
            chain_a.append(clean)
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            xyz_b = rot @ xyz + trans
            chain_b.append(f"{clean[:21]}B{clean[22:30]}{xyz_b[0]:8.3f}{xyz_b[1]:8.3f}{xyz_b[2]:8.3f}{clean[54:]}")
    return chain_a + ["TER\n"] + chain_b + ["TER\n"]


def superpose_1eqg_onto_6y3c(lines_1eqg: list[str], lines_6y3c_dimer: list[str]):
    """Kabsch C-alpha alignment mapping ovine COX-1 (1EQG) coordinates onto human PTGS1 (6Y3C)."""
    def get_ca(lines):
        return {
            int(ln[22:26]): (ln[17:20].strip(), np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]))
            for ln in lines
            if ln.startswith("ATOM  ") and ln[21].strip() == "A" and ln[12:16].strip() == "CA"
        }

    ca_1eqg, ca_6y3c = get_ca(lines_1eqg), get_ca(lines_6y3c_dimer)
    common = sorted(r for r in (set(ca_1eqg) & set(ca_6y3c)) if ca_1eqg[r][0] == ca_6y3c[r][0])
    p_pts = np.array([ca_1eqg[r][1] for r in common])
    q_pts = np.array([ca_6y3c[r][1] for r in common])
    cp, cq = p_pts.mean(axis=0), q_pts.mean(axis=0)

    u_mat, _, vt_mat = np.linalg.svd((p_pts - cp).T @ (q_pts - cq))
    sign = np.sign(np.linalg.det(vt_mat.T @ u_mat.T))
    rot = vt_mat.T @ np.diag([1.0, 1.0, sign]) @ u_mat.T
    return lambda xyz: (np.asarray(xyz, dtype=float) - cp) @ rot.T + cq


def extract_het_records(pdb_lines: list[str], resn: str, chain: str, rseq: int | None = None):
    """Extract heavy atoms for a specified co-crystal ligand or cofactor."""
    out_lines, pts = [], []
    for ln in pdb_lines:
        if ln.startswith("HETATM") and ln[17:20].strip() == resn and ln[21].strip() == chain:
            if rseq is not None and int(ln[22:26]) != rseq:
                continue
            if ln[16] not in (" ", "A"):
                continue
            el = (ln[76:78].strip() if len(ln) >= 78 else "").upper()
            if el == "H":
                continue
            out_lines.append(ln[:16] + " " + ln[17:])
            pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    return out_lines, np.array(pts)


def protonate_receptor_openmm(raw_atom_lines: list[str], out_clean_pdb: Path) -> list[str]:
    """Repair missing heavy atoms/non-standard residues (PDBFixer) and add hydrogens at pH 7.4 (OpenMM)."""
    tmp_in = out_clean_pdb.with_suffix(".tmp.pdb")
    tmp_in.write_text("".join(raw_atom_lines) + "END\n", encoding="utf-8")

    fixer = pdbfixer.PDBFixer(filename=str(tmp_in))
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()  # Converts modified CAS residues in 2H79/3GWS to CYS
    fixer.findMissingResidues()
    fixer.missingResidues = {}          # Avoid fabricating unmodeled long loops
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.addHydrogens(ff, pH=PHYSIOLOGICAL_PH)

    buf = io.StringIO()
    app.PDBFile.writeFile(modeller.topology, modeller.positions, buf, keepIds=True)
    prot_lines = [ln + "\n" for ln in buf.getvalue().splitlines() if ln.startswith(("ATOM  ", "TER"))]
    out_clean_pdb.write_text("".join(prot_lines) + "END\n", encoding="utf-8")
    tmp_in.unlink(missing_ok=True)
    return prot_lines


def write_receptor_pdbqt(prot_lines: list[str], cofactor_lines: list[str], out_pdbqt: Path) -> None:
    """Convert protonated receptor and optional Heme/Fe cofactor to rigid AutoDock Vina PDBQT."""
    heavy_xyz, heavy_el = [], []
    for ln in prot_lines + cofactor_lines:
        if ln.startswith(("ATOM  ", "HETATM")):
            el = (ln[76:78].strip() if len(ln) >= 78 else "").upper() or re.sub(r"[^A-Za-z]", "", ln[12:16])[:1]
            if el != "H":
                heavy_xyz.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
                heavy_el.append("FE" if el.startswith("FE") else el)
    hc_arr = np.array(heavy_xyz)

    hem_arom = {"CHA","CHB","CHC","CHD","C1A","C2A","C3A","C4A","C1B","C2B","C3B","C4B","C1C","C2C","C3C","C4C","C1D","C2D","C3D","C4D"}
    out_lines, serial = [], 0
    for is_cof, block in [(False, prot_lines), (True, cofactor_lines)]:
        for ln in block:
            if not ln.startswith(("ATOM  ", "HETATM")):
                continue
            aname, rname = ln[12:16].strip().upper(), ln[17:20].strip().upper()
            el = (ln[76:78].strip() if len(ln) >= 78 else "").upper() or ("FE" if aname.startswith("FE") else re.sub(r"[^A-Za-z]", "", aname)[:1])
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])

            charge = 0.0
            if el == "H":
                # Keep only polar hydrogens (HD) attached to N/O/S; merge non-polar H per AutoDock standard
                dists = np.linalg.norm(hc_arr - xyz, axis=1)
                near_el = heavy_el[int(np.argmin(dists))] if len(dists) and dists.min() < 1.38 else "C"
                if near_el not in ("N", "O", "S"):
                    continue
                ad_type, charge = "HD", 0.250
            elif el == "FE" or aname == "FE":
                ad_type, charge = "Fe", 0.400
            elif el == "C":
                is_arom = (
                    (rname in ("PHE", "TYR") and aname in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")) or
                    (rname == "TRP" and aname in ("CG", "CD1", "CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2")) or
                    (rname in ("HIS", "HID", "HIE", "HIP") and aname in ("CG", "CD2", "CE1")) or
                    (rname == "HEM" and aname in hem_arom)
                )
                ad_type = "A" if is_arom else "C"
            elif el == "N":
                ad_type = "NA" if (rname in ("HIS", "HID") and aname == "NE2") or (rname == "HIE" and aname == "ND1") else "N"
            elif el == "O":
                ad_type, charge = "OA", (-0.400 if aname in ("OD1", "OD2", "OE1", "OE2", "O1A", "O2A", "O1D", "O2D") else -0.250)
            else:
                ad_type = "SA" if el == "S" and rname in ("MET", "CYX") else el.capitalize()[:2]

            serial += 1
            tag = "HETATM" if is_cof else "ATOM  "
            out_lines.append(f"{tag}{serial:5d} {ln[12:54]}  1.00  0.00    {charge:6.3f} {ad_type:<2s}\n")
    out_pdbqt.write_text("".join(out_lines), encoding="utf-8")


def compute_spyrmsd_top1(exp_pdb_block: str, ref_smiles: str, docked_pdbqt: Path) -> float:
    """Compute in-place symmetry-corrected heavy-atom Top-1 RMSD (minimize=False) using spyrmsd."""
    pdb_mol = Chem.MolFromPDBBlock(exp_pdb_block, removeHs=True, sanitize=False)
    try:
        ref_mol = AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(Chem.MolFromSmiles(ref_smiles)), pdb_mol)
    except Exception:
        neu_smi = ref_smiles.replace("[O-]", "O").replace("[NH3+]", "N")
        ref_mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(neu_smi), pdb_mol)

    m1 = re.search(r"MODEL\s+1\b[\s\S]*?ENDMDL", docked_pdbqt.read_text(encoding="utf-8"))
    dock_mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(meeko.PDBQTMolecule(m1.group(0)))[0])

    # Normalize formal charges so spyrmsd compares pure heavy-atom graph connectivity
    for m in (ref_mol, dock_mol):
        for atom in m.GetAtoms():
            atom.SetFormalCharge(0)
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(0)
        Chem.SanitizeMol(m, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE)

    sr, sd = SpyMolecule.from_rdkit(ref_mol), SpyMolecule.from_rdkit(dock_mol)
    return float(spy_rmsd.symmrmsd(sd.coordinates, sr.coordinates, sd.atomicnums, sr.atomicnums, sd.adjacency_matrix, sr.adjacency_matrix, minimize=False))


def main():
    ensure_dirs()

    # 1. Prepare 11 PCP ligands + audit pH 7.4 neutral fraction via Henderson-Hasselbalch
    print("[1/3] Preparing 11 PCP ligands (RDKit ETKDGv3 + MMFF94s + Meeko)...")
    for p in POLLUTANTS:
        download_file(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{p['cid']}/SDF?record_type=3d", DIRS["raw_pdb"] / f"CID_{p['cid']}.sdf")
        frac_neutral = 1.0 / (1.0 + 10.0 ** (PHYSIOLOGICAL_PH - p["pka"]))
        safe_id = p["abbr"].replace(",", "_")
        info = prepare_ligand(p["smiles"], p["abbr"], DIRS["ligands"] / f"{safe_id}.pdbqt")
        print(f"  {p['abbr']:8s} | pKa={p['pka']:5.2f} ({frac_neutral*100:4.1f}% neutral) | {info['confs_converged']}/20 confs | E={info['min_energy']:.2f}")

    # 2. Download & prepare 8 human target receptors (+ 1EQG cross-docking reference for PTGS1)
    print("\n[2/3] Preparing receptors (PDBFixer + OpenMM AMBER14 pH 7.4) & validating redocking...")
    download_file("https://files.rcsb.org/download/1EQG.pdb", DIRS["raw_pdb"] / "1EQG.pdb")
    lines_1eqg = (DIRS["raw_pdb"] / "1EQG.pdb").read_text(encoding="utf-8", errors="replace").splitlines(True)

    grid_boxes, val_rows = {}, []
    for tgt in TARGETS:
        pid, pdb = tgt["id"], tgt["pdb"]
        raw_path = download_file(f"https://files.rcsb.org/download/{pdb}.pdb", DIRS["raw_pdb"] / f"{pdb}.pdb")
        raw_lines = raw_path.read_text(encoding="utf-8", errors="replace").splitlines(True)

        if pdb == "6Y3C":
            prot_in = build_6y3c_homodimer(raw_lines)
            tx = superpose_1eqg_onto_6y3c(lines_1eqg, prot_in)
            ibp_lines, _ = extract_het_records(lines_1eqg, "IBP", "A")
            hem_lines, _ = extract_het_records(lines_1eqg, "HEM", "A")
            exp_lig = [f"{l[:30]}{tx([float(l[30:38]),float(l[38:46]),float(l[46:54])])[0]:8.3f}"
                       f"{tx([float(l[30:38]),float(l[38:46]),float(l[46:54])])[1]:8.3f}"
                       f"{tx([float(l[30:38]),float(l[38:46]),float(l[46:54])])[2]:8.3f}{l[54:]}" for l in ibp_lines]
            cof_lines = [f"{l[:30]}{tx([float(l[30:38]),float(l[38:46]),float(l[46:54])])[0]:8.3f}"
                         f"{tx([float(l[30:38]),float(l[38:46]),float(l[46:54])])[1]:8.3f}"
                         f"{tx([float(l[30:38]),float(l[38:46]),float(l[46:54])])[2]:8.3f}{l[54:]}" for l in hem_lines]
            lig_pts = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in exp_lig])
        else:
            keep_ch = set(tgt["chains"])
            prot_in = [
                ln[:16] + " " + ln[17:]
                for ln in raw_lines
                if ln[21].strip() in keep_ch and ln[16] in (" ", "A")
                and (ln.startswith("ATOM  ") or (ln.startswith("HETATM") and ln[17:20].strip() == "CAS"))
            ]
            exp_lig, lig_pts = extract_het_records(raw_lines, tgt["lig_res"], tgt["lig_chain"], tgt["lig_rseq"])
            cof_lines = extract_het_records(raw_lines, "HEM", tgt["lig_chain"])[0] if tgt["keep_hem"] else []

        cx, cy, cz = lig_pts.mean(axis=0)
        grid_boxes[pid] = {"cx": round(float(cx), 3), "cy": round(float(cy), 3), "cz": round(float(cz), 3), "box": tgt["box"]}

        rec_pdb, rec_qt = DIRS["receptors"] / f"{pid}_{pdb}_pH74.pdb", DIRS["receptors"] / f"{pid}_{pdb}.pdbqt"
        prot_clean = protonate_receptor_openmm(prot_in, rec_pdb)
        if cof_lines:
            rec_pdb.write_text("".join(prot_clean) + "TER\n" + "".join(cof_lines) + "END\n", encoding="utf-8")
        write_receptor_pdbqt(prot_clean, cof_lines, rec_qt)

        exp_pdb_path = DIRS["redocking"] / f"{pid}_exp_ref.pdb"
        exp_pdb_path.write_text("".join(exp_lig) + "END\n", encoding="utf-8")
        ref_qt = DIRS["redocking"] / f"{pid}_ref.pdbqt"
        prepare_ligand(tgt["ref_smiles"], tgt["ref_name"], ref_qt)

        # Redock native reference ligand and verify RMSD <= 2.0 A
        redock_qt = DIRS["redocking"] / f"{pid}_redocked.pdbqt"
        subprocess.run([
            VINA_EXE, "--receptor", str(rec_qt), "--ligand", str(ref_qt),
            "--center_x", f"{cx:.3f}", "--center_y", f"{cy:.3f}", "--center_z", f"{cz:.3f}",
            "--size_x", f"{tgt['box']:.1f}", "--size_y", f"{tgt['box']:.1f}", "--size_z", f"{tgt['box']:.1f}",
            "--exhaustiveness", "32", "--num_modes", "20", "--energy_range", "5", "--seed", "2026",
            "--out", str(redock_qt),
        ], check=True, capture_output=True)

        rmsd = compute_spyrmsd_top1(exp_pdb_path.read_text(encoding="utf-8"), tgt["ref_smiles"], redock_qt)
        status = "Reference cross-docking" if pdb == "6Y3C" else ("PASS" if rmsd <= REDOCK_RMSD_THRESHOLD else "CHECK")
        val_rows.append({"Target": pid, "PDB": pdb, "Ref_Ligand": tgt["ref_name"], "Top1_spyrmsd_A": round(rmsd, 3), "Status": status})
        print(f"  {pid:7s} ({pdb}) | box=({cx:.2f}, {cy:.2f}, {cz:.2f}) | Top-1 spyrmsd={rmsd:.3f} A [{status}]")

    (DIRS["tables"] / "grid_boxes.json").write_text(json.dumps(grid_boxes, indent=2), encoding="utf-8")
    pd.DataFrame(val_rows).to_csv(DIRS["tables"] / "redocking_validation.csv", index=False)
    print("\n[3/3] Saved grid_boxes.json & redocking_validation.csv")


if __name__ == "__main__":
    main()
