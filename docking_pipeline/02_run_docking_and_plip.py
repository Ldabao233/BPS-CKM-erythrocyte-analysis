"""Step 2: Run 3-seed AutoDock Vina docking (88 pairs + controls) and PLIP non-covalent profiling."""

import concurrent.futures
import json
import os
import re
import subprocess
from pathlib import Path

import meeko
import numpy as np
import openbabel
import pandas as pd
from meeko import RDKitMolCreate

# Guard against Windows openbabel-wheel missing 'inchikey' plugin when PLIP initializes
os.environ.setdefault("BABEL_LIBDIR", os.path.dirname(openbabel.__file__))
from openbabel import pybel as _pybel

_orig_pybel_write = _pybel.Molecule.write
def _safe_pybel_write(self, format="smi", filename=None, overwrite=False, opt=None):
    if format == "inchikey" and "inchikey" not in _pybel.outformats:
        return "PLIPINCHIKEY\n" if filename is None else ""
    return _orig_pybel_write(self, format=format, filename=filename, overwrite=overwrite, opt=opt)

_pybel.Molecule.write = _safe_pybel_write
from plip.structure.preparation import PDBComplex

from config import DIRS, POLLUTANTS, TARGETS, VINA_ENERGY_RANGE, VINA_EXHAUSTIVENESS, VINA_EXE, VINA_NUM_MODES, VINA_SEEDS, ensure_dirs


def run_vina_job(job: tuple) -> float:
    """Execute one AutoDock Vina run (cached if output exists) and return the Top-1 affinity."""
    rec_qt, lig_qt, box, seed, out_qt = job
    if not out_qt.exists() or out_qt.stat().st_size < 200:
        cmd = [
            VINA_EXE, "--receptor", str(rec_qt), "--ligand", str(lig_qt),
            "--center_x", f"{box['cx']:.3f}", "--center_y", f"{box['cy']:.3f}", "--center_z", f"{box['cz']:.3f}",
            "--size_x", f"{box['box']:.1f}", "--size_y", f"{box['box']:.1f}", "--size_z", f"{box['box']:.1f}",
            "--exhaustiveness", str(VINA_EXHAUSTIVENESS), "--num_modes", str(VINA_NUM_MODES),
            "--energy_range", str(VINA_ENERGY_RANGE), "--seed", str(seed), "--cpu", "2", "--out", str(out_qt),
        ]
        subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=240)
    match = re.search(r"REMARK VINA RESULT:\s+([-\d.]+)", out_qt.read_text(encoding="utf-8"))
    return float(match.group(1))


def build_complex_and_profile_plip(rec_pdb: Path, docked_qt: Path, out_complex_pdb: Path) -> dict:
    """Reconstruct Top-1 docked protein-ligand PDB via Meeko and characterize interactions via PLIP."""
    qt_text = docked_qt.read_text(encoding="utf-8")
    m1 = re.search(r"MODEL\s+1\b[\s\S]*?ENDMDL", qt_text)
    lig_mol = RDKitMolCreate.from_pdbqt_mol(meeko.PDBQTMolecule(m1.group(0) if m1 else qt_text))[0]

    lines_out, serial = [], 0
    for ln in rec_pdb.read_text(encoding="utf-8").splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            rn = ln[17:20]
            if rn in ("HID", "HIE", "HIP"):
                ln = ln[:17] + "HIS" + ln[20:]
            elif rn == "CYX":
                ln = ln[:17] + "CYS" + ln[20:]
            serial += 1
            lines_out.append(f"{ln[:6]}{serial:5d}{ln[11:]}\n")
        elif ln.startswith("TER"):
            lines_out.append("TER\n")
    lines_out.append("TER\n")

    conf = lig_mol.GetConformer()
    elem_counts, serial_map = {}, {}
    for i, atom in enumerate(lig_mol.GetAtoms()):
        serial += 1
        serial_map[i] = serial
        sym = atom.GetSymbol()
        elem_counts[sym] = elem_counts.get(sym, 0) + 1
        aname = f"{sym}{elem_counts[sym]}"[:4]
        aname_fmt = f"{aname:>4s}" if len(sym) == 2 else f" {aname:<3s}"
        pos = conf.GetAtomPosition(i)
        lines_out.append(f"HETATM{serial:5d} {aname_fmt} LIG Z   1    {pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}  1.00  0.00          {sym:>2s}\n")
    for bond in lig_mol.GetBonds():
        lines_out.append(f"CONECT{serial_map[bond.GetBeginAtomIdx()]:5d}{serial_map[bond.GetEndAtomIdx()]:5d}\n")
    lines_out.append("END\n")
    out_complex_pdb.write_text("".join(lines_out), encoding="utf-8")

    mol_plip = PDBComplex()
    mol_plip.load_pdb(str(out_complex_pdb))
    mol_plip.analyze()

    contacts_3d, res_by_type = [], {k: set() for k in ("hbond", "hydrophobic", "pistacking", "halogen", "saltbridge", "pication")}
    for bsid, iset in mol_plip.interaction_sets.items():
        if not str(bsid).startswith("LIG:Z"):
            continue
        for hb in list(iset.hbonds_ldon) + list(iset.hbonds_pdon):
            rk = f"{hb.restype}{hb.resnr}({hb.reschain})"
            res_by_type["hbond"].add(rk)
            contacts_3d.append({"type": "hbond", "rk": rk, "chain": hb.reschain, "resnr": int(hb.resnr), "resn": hb.restype, "dist": round(float(hb.distance_ad), 2), "p1": list(hb.a.coords), "p2": list(hb.d.coords)})
        for hy in iset.hydrophobic_contacts:
            rk = f"{hy.restype}{hy.resnr}({hy.reschain})"
            res_by_type["hydrophobic"].add(rk)
            contacts_3d.append({"type": "hydrophobic", "rk": rk, "chain": hy.reschain, "resnr": int(hy.resnr), "resn": hy.restype, "dist": round(float(hy.distance), 2), "p1": list(hy.ligatom.coords), "p2": list(hy.bsatom.coords)})
        for ps in iset.pistacking:
            rk = f"{ps.restype}{ps.resnr}({ps.reschain})"
            res_by_type["pistacking"].add(rk)
            contacts_3d.append({"type": "pistacking", "rk": rk, "chain": ps.reschain, "resnr": int(ps.resnr), "resn": ps.restype, "dist": round(float(ps.distance), 2), "p1": list(ps.ligandring.center), "p2": list(ps.proteinring.center)})
        for hx in iset.halogen_bonds:
            rk = f"{hx.restype}{hx.resnr}({hx.reschain})"
            res_by_type["halogen"].add(rk)
            contacts_3d.append({"type": "halogen", "rk": rk, "chain": hx.reschain, "resnr": int(hx.resnr), "resn": hx.restype, "dist": round(float(hx.distance), 2), "p1": list(hx.don.x.coords), "p2": list(hx.acc.o.coords)})
        for sb in list(iset.saltbridge_lneg) + list(iset.saltbridge_pneg):
            rk = f"{sb.restype}{sb.resnr}({sb.reschain})"
            res_by_type["saltbridge"].add(rk)
            contacts_3d.append({"type": "saltbridge", "rk": rk, "chain": sb.reschain, "resnr": int(sb.resnr), "resn": sb.restype, "dist": round(float(sb.distance), 2), "p1": list(sb.negative.center), "p2": list(sb.positive.center)})
        for pc in list(iset.pication_laro) + list(iset.pication_paro):
            rk = f"{pc.restype}{pc.resnr}({pc.reschain})"
            res_by_type["pication"].add(rk)
            contacts_3d.append({"type": "pication", "rk": rk, "chain": pc.reschain, "resnr": int(pc.resnr), "resn": pc.restype, "dist": round(float(pc.distance), 2), "p1": list(pc.ring.center), "p2": list(pc.charge.center)})

    all_res = set().union(*res_by_type.values())
    return {"res_by_type": {k: sorted(v) for k, v in res_by_type.items()}, "all_res": all_res, "contacts_3d": contacts_3d}


def main():
    ensure_dirs()
    grid_boxes = json.loads((DIRS["tables"] / "grid_boxes.json").read_text(encoding="utf-8"))

    # 1. Queue 3-seed Vina docking for 8 positive controls (24 runs) + 88 pollutant-target pairs (264 runs)
    jobs, keys = [], []
    for tgt in TARGETS:
        pid, rec_qt = tgt["id"], DIRS["receptors"] / f"{tgt['id']}_{tgt['pdb']}.pdbqt"
        box = grid_boxes[pid]
        for sd in VINA_SEEDS:
            jobs.append((rec_qt, DIRS["redocking"] / f"{pid}_ref.pdbqt", box, sd, DIRS["docking"] / f"{pid}__POSCTRL__seed{sd}.pdbqt"))
            keys.append((pid, "POSCTRL", sd))
        for p in POLLUTANTS:
            safe_ab = p["abbr"].replace(",", "_")
            for sd in VINA_SEEDS:
                jobs.append((rec_qt, DIRS["ligands"] / f"{safe_ab}.pdbqt", box, sd, DIRS["docking"] / f"{pid}__{safe_ab}__seed{sd}.pdbqt"))
                keys.append((pid, p["abbr"], sd))

    print(f"[1/2] Running {len(jobs)} AutoDock Vina v1.2.5 jobs (exhaustiveness={VINA_EXHAUSTIVENESS}, 3 seeds)...")
    scores = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        for key, score in zip(keys, pool.map(run_vina_job, jobs)):
            scores[key] = score

    # 2. Aggregate 3-seed median scores & profile PLIP interactions on median-seed complexes
    print("[2/2] Aggregating median docking scores and profiling PLIP interactions...")
    full_rows, plip_rows, plip_3d_records = [], [], []
    matrix_dict = {p["abbr"]: {} for p in POLLUTANTS}

    for tgt in TARGETS:
        pid = tgt["id"]
        rec_pdb = DIRS["receptors"] / f"{pid}_{tgt['pdb']}_pH74.pdb"
        ref_vals = [scores[(pid, "POSCTRL", sd)] for sd in VINA_SEEDS]
        ref_med = float(np.median(ref_vals))
        ref_med_sd = VINA_SEEDS[int(np.argmin([abs(v - ref_med) for v in ref_vals]))]
        ref_plip = build_complex_and_profile_plip(
            rec_pdb, DIRS["docking"] / f"{pid}__POSCTRL__seed{ref_med_sd}.pdbqt", DIRS["complexes"] / f"{pid}__POSCTRL.pdb"
        )

        for p in POLLUTANTS:
            abbr, safe_ab = p["abbr"], p["abbr"].replace(",", "_")
            vals = [scores[(pid, abbr, sd)] for sd in VINA_SEEDS]
            med = float(np.median(vals))
            med_sd = VINA_SEEDS[int(np.argmin([abs(v - med) for v in vals]))]
            matrix_dict[abbr][pid] = round(med, 2)

            cpx_pdb = DIRS["complexes"] / f"{pid}__{safe_ab}.pdb"
            plip_res = build_complex_and_profile_plip(rec_pdb, DIRS["docking"] / f"{pid}__{safe_ab}__seed{med_sd}.pdbqt", cpx_pdb)
            shared_res = sorted(plip_res["all_res"] & ref_plip["all_res"])

            full_rows.append({
                "Target": pid, "PDB_ID": tgt["pdb"], "Pollutant": abbr, "Class": p["class"],
                "Seed_2026": vals[0], "Seed_2027": vals[1], "Seed_2028": vals[2],
                "Median_Score_kcal_mol": round(med, 2), "Positive_Control_Median": round(ref_med, 2),
                "Delta_S_vs_Ref": round(med - ref_med, 2),
                "Shared_Ref_Count": len(shared_res), "Shared_Ref_Residues": ";".join(shared_res),
            })
            plip_rows.append({
                "Target": pid, "Pollutant": abbr, "Median_Score": round(med, 2),
                "Hydrogen_Bonds": ";".join(plip_res["res_by_type"]["hbond"]) or "None",
                "Hydrophobic_Contacts": ";".join(plip_res["res_by_type"]["hydrophobic"]) or "None",
                "Pi_Pi_Stacking": ";".join(plip_res["res_by_type"]["pistacking"]) or "None",
                "Halogen_Bonds": ";".join(plip_res["res_by_type"]["halogen"]) or "None",
                "Shared_Ref_Count": len(shared_res),
            })
            plip_3d_records.append({
                "target": pid, "pdb": tgt["pdb"], "abbr": abbr, "median_score": round(med, 2),
                "keep_hem": tgt["keep_hem"], "complex_pdb": str(cpx_pdb),
                "shared_ref_residues": shared_res, "contacts_3d": plip_res["contacts_3d"],
            })

    pd.DataFrame(full_rows).to_csv(DIRS["tables"] / "docking_scores_full.csv", index=False)
    pd.DataFrame(plip_rows).to_csv(DIRS["tables"] / "plip_interactions.csv", index=False)
    mat_df = pd.DataFrame.from_dict(matrix_dict, orient="index")[[t["id"] for t in TARGETS]]
    mat_df.index.name = "Compound"
    mat_df.to_csv(DIRS["tables"] / "docking_score_matrix_11x8.csv")
    (DIRS["tables"] / "plip_3d_contacts.json").write_text(json.dumps(plip_3d_records, indent=2), encoding="utf-8")
    print("Saved docking matrices, PLIP summary tables, and 3D interaction JSON.")


if __name__ == "__main__":
    main()
