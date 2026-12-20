"""Step 3: Plot the 11x8 AutoDock Vina heatmap and PyMOL/PLIP 3D poses."""

import json
import math
import os
from pathlib import Path

os.environ.setdefault("PYOPENGL_PLATFORM", "osmesa")

import pymol
pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()
from pymol import cmd

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.patheffects as patheffects
import matplotlib.pyplot as plt
from matplotlib.patches import ConnectionPatch
import numpy as np
import pandas as pd
from PIL import Image

from config import CLASS_COLORS, DIRS, POLLUTANTS, REPRESENTATIVE_COMPLEXES, TARGETS, ensure_dirs

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
})


def plot_docking_heatmap(mat_csv: Path, out_stem: Path) -> None:
    """Render the 11 PCPs x 8 targets AutoDock Vina median score heatmap."""
    df_mat = pd.read_csv(mat_csv).set_index("Compound")
    poll_order = [p["abbr"] for p in POLLUTANTS]
    tgt_ids = [t["id"] for t in TARGETS]
    mat = df_mat.reindex(index=poll_order, columns=tgt_ids).values.astype(float)

    fig = plt.figure(figsize=(11.4, 8.2), facecolor="white")
    gs = gridspec.GridSpec(1, 2, width_ratios=[0.045, 1.0], wspace=0.04)
    ax_strip, ax_heat = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])

    for i, p in enumerate(POLLUTANTS):
        ax_strip.add_patch(mpatches.Rectangle((0, i - 0.5), 1, 1, facecolor=CLASS_COLORS[p["class"]], edgecolor="white", lw=1.2))
    ax_strip.set_xlim(0, 1)
    ax_strip.set_ylim(len(poll_order) - 0.5, -0.5)
    ax_strip.set_yticks(np.arange(len(poll_order)))
    ax_strip.set_yticklabels([p["abbr"] for p in POLLUTANTS], fontsize=10, fontweight="bold")
    ax_strip.set_xticks([0.5])
    ax_strip.set_xticklabels(["Group"], rotation=90, fontsize=9.5, fontweight="bold")
    for sp in ax_strip.spines.values():
        sp.set_visible(False)

    vmin, vmax = -10.6, -4.6
    im = ax_heat.imshow(mat, aspect="auto", cmap="Spectral", vmin=vmin, vmax=vmax)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            nv = (val - vmin) / (vmax - vmin)
            tc = "white" if (nv < 0.24 or nv > 0.82) else "#0F172A"
            ax_heat.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=9.4, fontweight="bold", color=tc)

    ax_heat.set_yticks(np.arange(len(poll_order)))
    ax_heat.tick_params(axis="y", labelleft=False, left=False)
    ax_heat.set_xticks(np.arange(len(tgt_ids)))
    ax_heat.set_xticklabels(tgt_ids, fontsize=9.8, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax_heat, pad=0.025, shrink=0.86)
    cbar.set_label("Vina score (kcal/mol)", fontsize=10, fontweight="bold")
    ax_heat.set_title("Targeted AutoDock Vina Score Matrix (11 PCPs x 8 Target Pockets)", fontsize=11.8, fontweight="bold", pad=12)

    fig.savefig(f"{out_stem}.png", dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{out_stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def build_full_heme_bonds() -> None:
    """Explicitly connect HEM heavy atoms & Fe-N bonds so PyMOL renders the full porphyrin ring."""
    atoms = cmd.get_model("resn HEM and not elem H").atom
    if not atoms:
        return
    coords = np.array([a.coord for a in atoms], dtype=float)
    elems, ids = [a.symbol.upper() for a in atoms], [a.id for a in atoms]
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            dist = float(np.linalg.norm(coords[i] - coords[j]))
            if elems[i] != "FE" and elems[j] != "FE" and dist <= 1.80:
                cmd.bond(f"resn HEM and id {ids[i]}", f"resn HEM and id {ids[j]}")
            elif {elems[i], elems[j]} == {"FE", "N"} and dist <= 2.35:
                cmd.bond(f"resn HEM and id {ids[i]}", f"resn HEM and id {ids[j]}")
    cmd.show("sticks", "resn HEM and not elem H")
    cmd.set("stick_radius", 0.13, "resn HEM")
    cmd.color("hem_crimson", "resn HEM and elem C")
    cmd.color("atom_red", "resn HEM and elem O")
    cmd.color("atom_blue", "resn HEM and elem N")
    cmd.show("spheres", "resn HEM and elem Fe")
    cmd.set("sphere_scale", 0.36, "resn HEM and elem Fe")
    cmd.color("hem_fe", "resn HEM and elem Fe")


def project_3d_to_2d(pts3d: np.ndarray, view: tuple, width: int, height: int, fov: float = 20.0) -> np.ndarray:
    """Project 3D world coordinates to pixel coordinates under PyMOL orthoscopic view."""
    rot = np.array(view[0:9], dtype=float).reshape(3, 3)
    cam_shift, origin = np.array(view[9:12], dtype=float), np.array(view[12:15], dtype=float)
    half_h = -float(view[11]) * math.tan(math.radians(fov / 2.0))
    half_w = half_h * (width / float(height))
    p_cam = (rot.T @ (np.atleast_2d(pts3d) - origin).T).T + cam_shift
    return np.column_stack([width * (0.5 + p_cam[:, 0] / (2.0 * half_w)), height * (0.5 - p_cam[:, 1] / (2.0 * half_h))])


def render_pymol_plip_complex(rec: dict) -> None:
    """Render global (0% transparent) + zoomed pocket (78% transparent) dual-panel figure via PyMOL ray tracing."""
    target, abbr = rec["target"], rec["abbr"]
    pdb_path = Path(rec["complex_pdb"])
    shared_set = set(rec["shared_ref_residues"])
    if not shared_set:
        return

    cmd.reinitialize()
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("orthoscopic", 1)
    cmd.set("field_of_view", 20.0)
    cmd.set("ray_shadows", 0)
    cmd.set("cartoon_fancy_helices", 1)

    for cname, rgb in [
        ("prot_bluegray", [0.70, 0.78, 0.86]), ("lig_orange", [0.95, 0.54, 0.14]),
        ("res_darkblue", [0.16, 0.31, 0.56]),  ("atom_red", [0.88, 0.16, 0.16]),
        ("atom_blue", [0.15, 0.42, 0.92]),     ("atom_yellow", [0.92, 0.76, 0.08]),
        ("atom_green", [0.10, 0.68, 0.28]),    ("hem_crimson", [0.72, 0.22, 0.28]),
        ("hem_fe", [0.85, 0.24, 0.14]),        ("dash_hb", [0.08, 0.68, 0.28]),
        ("dash_hy", [0.45, 0.49, 0.55]),       ("dash_pi", [0.88, 0.72, 0.06]),
        ("dash_ha", [0.02, 0.56, 0.84]),
    ]:
        cmd.set_color(cname, rgb)

    cmd.load(str(pdb_path), "cpx")
    assert cmd.count_atoms("all") > 0, f"Empty PDB: {pdb_path}"

    # Display only ligand + PLIP interacting residues shared with reference control
    res_clauses = []
    for rk in sorted(shared_set):
        m = re.match(r"([A-Z]+)(\d+)\(([A-Za-z0-9])\)", rk)
        if m:
            res_clauses.append(f"(chain {m.group(3)} and resi {m.group(2)})")
    cmd.select("lig", "resn LIG")
    cmd.select("key_res", " or ".join(res_clauses))

    cmd.hide("everything", "all")
    cmd.show("cartoon", "polymer.protein")
    cmd.color("prot_bluegray", "polymer.protein")
    cmd.show("sticks", "lig or key_res")
    cmd.color("lig_orange", "lig and elem C")
    cmd.color("res_darkblue", "key_res and elem C")
    if rec["keep_hem"] and cmd.count_atoms("resn HEM") > 0:
        build_full_heme_bonds()
    for el, col in [("O", "atom_red"), ("N", "atom_blue"), ("S", "atom_yellow"), ("Cl", "atom_green")]:
        if cmd.count_atoms(f"(lig or key_res) and elem {el}") > 0:
            cmd.color(col, f"(lig or key_res) and elem {el}")
    cmd.hide("everything", "elem H")
    cmd.set("stick_radius", 0.19, "lig")
    cmd.set("stick_radius", 0.14, "key_res")

    # Draw PLIP contacts on shared residues (all polar + shortest hydrophobic per shared residue)
    polar_cts = [c for c in rec["contacts_3d"] if c["rk"] in shared_set and c["type"] != "hydrophobic"]
    polar_rks = {c["rk"] for c in polar_cts}
    best_hy = {}
    for c in sorted(rec["contacts_3d"], key=lambda x: x["dist"]):
        if c["rk"] in shared_set and c["type"] == "hydrophobic" and c["rk"] not in polar_rks:
            best_hy.setdefault(c["rk"], c)
    shown_cts = polar_cts + list(best_hy.values())

    cmd.set("dash_gap", 0.22)
    cmd.set("dash_length", 0.28)
    for idx, ct in enumerate(shown_cts):
        p1, p2, dn = f"pa_{idx}_1", f"pa_{idx}_2", f"plip_{idx}"
        cmd.pseudoatom(p1, pos=ct["p1"])
        cmd.pseudoatom(p2, pos=ct["p2"])
        cmd.distance(dn, p1, p2)
        cmd.hide("labels", dn)
        cmd.hide("everything", f"{p1} or {p2}")
        col = {"hbond": "dash_hb", "pistacking": "dash_pi", "halogen": "dash_ha"}.get(ct["type"], "dash_hy")
        cmd.color(col, dn)
        cmd.set("dash_radius", 0.068 if ct["type"] != "hydrophobic" else 0.048, dn)

    # Global opaque view (0% transparency) & local zoomed pocket view (78% transparency)
    w_img, h_img = 1800, 1800
    cmd.set("cartoon_transparency", 0.0, "polymer.protein")
    cmd.zoom("polymer.protein", buffer=0.8, complete=1)
    view_glob = cmd.get_view()
    glob_png = DIRS["pymol"] / f"{target}__{abbr}_global.png"
    cmd.png(str(glob_png), width=w_img, height=h_img, dpi=600, ray=1)

    zoom_sel = "lig or key_res or (resn HEM and not elem H)" if (rec["keep_hem"] and cmd.count_atoms("resn HEM") > 0) else "lig or key_res"
    cmd.set("cartoon_transparency", 0.78, "polymer.protein")
    cmd.zoom(zoom_sel, buffer=2.6, complete=1)
    view_loc = cmd.get_view()
    loc_png = DIRS["pymol"] / f"{target}__{abbr}_local.png"
    cmd.png(str(loc_png), width=w_img, height=h_img, dpi=600, ray=1)
    cmd.save(str(DIRS["pymol"] / f"{target}__{abbr}.pse"))

    # Compose dual-panel Figure 2B card with dashed grey pocket callout & distance labels (Angstrom)
    fig = plt.figure(figsize=(10.8, 5.2), facecolor="white")
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.0, 1.0], wspace=0.10)
    ax_g, ax_l = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    ax_g.imshow(np.array(Image.open(glob_png)), extent=[0, w_img, h_img, 0]); ax_g.axis("off")
    ax_l.imshow(np.array(Image.open(loc_png)), extent=[0, w_img, h_img, 0]); ax_l.axis("off")

    pts_g = project_3d_to_2d(np.array(cmd.get_coords(zoom_sel)), view_glob, w_img, h_img)
    pad = 50.0
    bx0, by0 = max(12.0, pts_g[:, 0].min() - pad), max(12.0, pts_g[:, 1].min() - pad)
    bx1, by1 = min(w_img - 12.0, pts_g[:, 0].max() + pad), min(h_img - 12.0, pts_g[:, 1].max() + pad)
    ax_g.add_patch(mpatches.Rectangle((bx0, by0), bx1 - bx0, by1 - by0, fill=False, edgecolor="#666666", lw=1.1, ls=(0, (5, 3))))
    ax_l.add_patch(mpatches.Rectangle((6, 6), w_img - 12, h_img - 12, fill=False, edgecolor="#666666", lw=1.2, ls=(0, (5, 3))))
    fig.add_artist(ConnectionPatch((bx1, by0), (6, 6), ax_g.transData, ax_l.transData, color="#666666", lw=1.0, ls=(0, (5, 3))))
    fig.add_artist(ConnectionPatch((bx1, by1), (6, h_img - 6), ax_g.transData, ax_l.transData, color="#666666", lw=1.0, ls=(0, (5, 3))))

    halo = [patheffects.withStroke(linewidth=2.8, foreground="white")]
    for ct in [c for c in shown_cts if c["type"] != "hydrophobic"]:
        mid = project_3d_to_2d(0.5 * (np.array(ct["p1"]) + np.array(ct["p2"])), view_loc, w_img, h_img)[0]
        ax_l.text(mid[0], mid[1] - 28, f"{ct['dist']:.1f} \u00c5", fontsize=9.5, fontweight="bold", color="#047857", ha="center", path_effects=halo)

    fig.suptitle(f"{target}-{abbr} (Vina score = {rec['median_score']:.2f} kcal/mol)", fontsize=11.5, fontweight="bold", y=0.96)
    fig.savefig(str(DIRS["pymol"] / f"{target}__{abbr}_dual.png"), dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(str(DIRS["pymol"] / f"{target}__{abbr}_dual.pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    ensure_dirs()
    plot_docking_heatmap(DIRS["tables"] / "docking_score_matrix_11x8.csv", DIRS["figures"] / "Figure2A_Docking_Heatmap")

    records = json.loads((DIRS["tables"] / "plip_3d_contacts.json").read_text(encoding="utf-8"))
    rec_lookup = {(r["target"], r["abbr"]): r for r in records}
    for target, abbr in REPRESENTATIVE_COMPLEXES:
        if (target, abbr) in rec_lookup:
            render_pymol_plip_complex(rec_lookup[(target, abbr)])
            print(f"Rendered 600 DPI PyMOL dual-panel & .pse for {target}-{abbr}")

    cmd.quit()


if __name__ == "__main__":
    main()
