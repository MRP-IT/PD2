#!/usr/bin/env python3
import argparse
import csv
import os
import sys
import numpy as np

from Bio.PDB import PDBParser, Superimposer, is_aa

# Matplotlib for headless image saving
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm


def _parse_args():

    p = argparse.ArgumentParser(
        description="Compare binding modes of protein–peptide complexes via contact maps and RMSD."
    )
    p.add_argument("ref_pdb", help="Reference complex PDB (default: protein=A, peptide=B)")
    p.add_argument("dock_pdb", help="Redocked complex PDB (default: protein=A, peptide=B)")
    p.add_argument("--cutoff", type=float, default=-1,
                   help="Heavy-atom contact cutoff in Å (default: 5.0)")
    p.add_argument("--use_ca", action="store_true",
                   help="Use Cα–Cα distance for contacts instead of heavy-atom min distance")
    p.add_argument("--ref_protein_chain", default="A",
                   help="Chain ID for the protein in reference complex (default: A)")
    p.add_argument("--ref_peptide_chain", default="B",
                   help="Chain ID for the peptide in reference complex (default: B)")
    p.add_argument("--dock_protein_chain", default="A",
                   help="Chain ID for the protein in docked complex (default: A)")
    p.add_argument("--dock_peptide_chain", default="B",
                   help="Chain ID for the peptide in docked complex (default: B)")
    p.add_argument("--out_prefix", default="comparison", help="Output file prefix")

    p.add_argument("--fig_prefix", default=None,
                   help="Filename prefix for saved contact-map images (PNG). "
                        "Defaults to base of --out or derived from PDB names.")
    p.add_argument("--dpi", type=int, default=200, help="DPI for saved images (default: 200)")
    p.add_argument("--no_labels", action="store_true",
                   help="Do not draw residue labels on axes (auto-disabled for large matrices)")
    p.add_argument("--save_images", action="store_true",
                   help="Save contact map images (PNG files)")
    p.add_argument("--print_report", action="store_true",
                   help="Print report to stdout")
    return p.parse_args()


def _load_structure(path):

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("x", path)
    model = list(structure)[0]  # first model
    return model


def _get_chain(model, chain_id):

    chains = {c.id: c for c in model.get_chains()}
    if chain_id not in chains:
        raise ValueError(f"Chain {chain_id} not found. Available: {list(chains.keys())}")
    return chains[chain_id]


def _residue_id(res):

    # (resseq, icode) to keep ordering stable
    return (res.id[1], res.id[2].strip() if isinstance(res.id[2], str) else res.id[2])


def _sorted_residues(chain, allow_non_standard=True):

    res = []
    for r in chain.get_residues():
        if is_aa(r, standard=not allow_non_standard):
            res.append(r)
    res.sort(key=_residue_id)
    return res


def _heavy_atoms(res):

    return [a for a in res.get_atoms()
            if (a.element is None or a.element.upper() != "H") and a.get_name()[0] != "H"]


def _ca_atom(res):

    a = res["CA"] if "CA" in res else None
    return [a] if a else []


def _min_inter_res_distance(resA, resB, use_ca=False):

    atomsA = _ca_atom(resA) if use_ca else _heavy_atoms(resA)
    atomsB = _ca_atom(resB) if use_ca else _heavy_atoms(resB)
    if len(atomsA) == 0 or len(atomsB) == 0:
        return np.inf
    coordsA = np.array([a.coord for a in atomsA])
    coordsB = np.array([b.coord for b in atomsB])
    dists = np.sqrt(((coordsA[:, None, :] - coordsB[None, :, :]) ** 2).sum(axis=2))
    return float(dists.min())


def _build_contact_and_distance_matrices(chain_prot, chain_pep, cutoff=5.0, use_ca=False):

    prot_res = _sorted_residues(chain_prot)
    pep_res  = _sorted_residues(chain_pep)
    M, N = len(prot_res), len(pep_res)
    C = np.zeros((M, N), dtype=np.uint8)
    D = np.full((M, N), np.inf, dtype=float)
    for i, rA in enumerate(prot_res):
        for j, rB in enumerate(pep_res):
            d = _min_inter_res_distance(rA, rB, use_ca=use_ca)
            D[i, j] = d
            if d <= cutoff:
                C[i, j] = 1
    prot_labels = [f"{r.get_resname().strip()}:{r.id[1]}{(r.id[2] or '').strip()}" for r in prot_res]
    pep_labels  = [f"{r.get_resname().strip()}:{r.id[1]}{(r.id[2] or '').strip()}" for r in pep_res]
    return C, D, prot_labels, pep_labels


def _contact_sets(C):

    idx = set(zip(*np.where(C == 1)))
    return idx, int(C.sum())


def _jaccard(C1, C2):

    S1, _ = _contact_sets(C1)
    S2, _ = _contact_sets(C2)
    if len(S1) == 0 and len(S2) == 0:
        return 1.0
    inter = len(S1 & S2)
    union = len(S1 | S2)
    return inter / union if union else 0.0


def _precision_recall_f1(C_ref, C_pred):

    S_ref, _ = _contact_sets(C_ref)
    S_pred, _ = _contact_sets(C_pred)
    tp = len(S_ref & S_pred)
    fp = len(S_pred - S_ref)
    fn = len(S_ref - S_pred)
    prec = tp / (tp + fp) if (tp + fp) else (1.0 if tp == 0 and fp == 0 else 0.0)
    rec  = tp / (tp + fn) if (tp + fn) else (1.0 if tp == 0 and fn == 0 else 0.0)
    f1   = (2*prec*rec)/(prec+rec) if (prec+rec) else 0.0
    return prec, rec, f1, tp, fp, fn


def _pearson_spearman_on_distances(D1, D2):

    mask = np.isfinite(D1) & np.isfinite(D2)
    if mask.sum() < 3:
        return np.nan, np.nan
    x = D1[mask]; y = D2[mask]
    def pearson(a,b):
        if np.allclose(a, a.mean()) or np.allclose(b, b.mean()):
            return np.nan
        return float(np.corrcoef(a, b)[0,1])
    def spearman(a,b):
        def rank(v):
            tmp = v.argsort(kind="mergesort")
            r = np.empty_like(tmp, dtype=float)
            r[tmp] = np.arange(len(v))
            _, inv, counts = np.unique(v, return_inverse=True, return_counts=True)
            sums = np.bincount(inv, r)
            av = sums / counts
            return av[inv]
        ra, rb = rank(a), rank(b)
        return pearson(ra, rb)
    return pearson(x, y), spearman(x, y)


def _match_ca_atoms(chainA1, chainA2):

    res1 = {_residue_id(r): r for r in _sorted_residues(chainA1)}
    res2 = {_residue_id(r): r for r in _sorted_residues(chainA2)}
    keys = sorted(set(res1.keys()) & set(res2.keys()))
    A = []
    B = []
    for k in keys:
        r1 = res1[k]; r2 = res2[k]
        if "CA" in r1 and "CA" in r2:
            A.append(r1["CA"])
            B.append(r2["CA"])
    return A, B


def _match_backbone_atoms(chain1, chain2):

    r1 = {_residue_id(res): res for res in _sorted_residues(chain1)}
    r2 = {_residue_id(res): res for res in _sorted_residues(chain2)}
    keys = sorted(set(r1) & set(r2))
    A, B = [], []
    for k in keys:
        for name in ("N", "CA", "C"):
            if name in r1[k] and name in r2[k]:
                A.append(r1[k][name])
                B.append(r2[k][name])
    return A, B


def _backbone_atoms_on_res_indices(chain, indices):

    atoms = []
    residues = _sorted_residues(chain)
    for i in indices:
        r = residues[i]
        for name in ("N", "CA", "C"):
            if name in r:
                atoms.append(r[name])
    return atoms


def _apply_rot_trans_to_chain(chain, rot, tran):

    for a in chain.get_atoms():
        a.coord = np.dot(a.coord, rot) + tran


def _rmsd_atoms(A, B):

    if len(A) == 0 or len(B) == 0 or len(A) != len(B):
        return np.nan
    X = np.array([a.coord for a in A])
    Y = np.array([b.coord for b in B])
    diff = X - Y
    return float(np.sqrt((diff*diff).sum() / len(A)))


def _interface_indices_from_contacts(C):

    pep_if = sorted(set(j for i,j in zip(*np.where(C==1))))
    prot_if = sorted(set(i for i,j in zip(*np.where(C==1))))
    return prot_if, pep_if


def _list_contact_differences(C_ref, C_dock, prot_labels, pep_labels, max_list=50):

    S_ref, _ = _contact_sets(C_ref)
    S_dock, _ = _contact_sets(C_dock)
    lost = sorted(S_ref - S_dock)
    gained = sorted(S_dock - S_ref)
    def pretty(pairs):
        out = []
        for (i,j) in pairs[:max_list]:
            out.append(f"{prot_labels[i]} — {pep_labels[j]}")
        more = max(0, len(pairs) - max_list)
        return out, more
    lost_list, lost_more = pretty(lost)
    gained_list, gained_more = pretty(gained)
    return lost_list, lost_more, gained_list, gained_more


def _per_residue_conservation(C_ref, C_dock, pep_labels):

    M, N = C_ref.shape
    vals = []
    for j in range(N):
        ref_contacts = C_ref[:, j].sum()
        if ref_contacts == 0:
            vals.append((pep_labels[j], None))
        else:
            preserved = ((C_ref[:, j] == 1) & (C_dock[:, j] == 1)).sum()
            vals.append((pep_labels[j], preserved / ref_contacts))
    return vals


# ---------- New plotting helpers ----------

def _auto_label_step(n):

    # Keep at most ~40 tick labels visible
    if n <= 40: return 1
    return max(1, n // 40)


def _save_contact_matrix_png(C, prot_labels, pep_labels, path, title="", dpi=200, draw_labels=True):

    fig, ax = plt.subplots(figsize=(min(12, 0.2*max(6, C.shape[1])),  # width ~ peptide length
                                    min(12, 0.2*max(6, C.shape[0])))) # height ~ protein length
    im = ax.imshow(C, interpolation="nearest", aspect="auto")
    ax.set_title(title, fontsize=12)

    show_labels = draw_labels and (C.shape[0] <= 60 and C.shape[1] <= 60)
    if show_labels:
        step_y = _auto_label_step(len(prot_labels))
        step_x = _auto_label_step(len(pep_labels))
        ax.set_yticks(np.arange(0, len(prot_labels), step_y))
        ax.set_yticklabels([prot_labels[i] for i in range(0, len(prot_labels), step_y)], fontsize=8)
        ax.set_xticks(np.arange(0, len(pep_labels), step_x))
        ax.set_xticklabels([pep_labels[i] for i in range(0, len(pep_labels), step_x)], fontsize=8, rotation=90)
        ax.set_ylabel("Protein residues")
        ax.set_xlabel("Peptide residues")
    else:
        ax.set_yticks([])
        ax.set_xticks([])
        ax.set_ylabel("Protein (len={})".format(C.shape[0]))
        ax.set_xlabel("Peptide (len={})".format(C.shape[1]))

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Contact (0/1)")
    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def _save_diff_matrix_png(C_ref, C_dock, path, title="", dpi=200, draw_labels=True,
                         prot_labels=None, pep_labels=None):

    # diff = +1 gained, 0 unchanged/none, -1 lost
    diff = C_dock.astype(int) - C_ref.astype(int)
    # Colors: lost (red), none (light gray), gained (green)
    cmap = ListedColormap(["#d73027", "#f0f0f0", "#1a9850"])
    norm = BoundaryNorm([-1.5, -0.5, 0.5, 1.5], cmap.N)
    fig, ax = plt.subplots(
        figsize=(
            min(12, 0.2 * max(6, diff.shape[1])),  # width ~ peptide length
            min(12, 0.2 * max(6, diff.shape[0]))   # height ~ protein length
        )
    )

    im = ax.imshow(diff, cmap=cmap, norm=norm, interpolation="nearest", aspect="auto")
    ax.set_title(title, fontsize=12)

    show_labels = draw_labels and prot_labels is not None and pep_labels is not None \
                  and (diff.shape[0] <= 60 and diff.shape[1] <= 60)
    if show_labels:
        step_y = _auto_label_step(len(prot_labels))
        step_x = _auto_label_step(len(pep_labels))
        ax.set_yticks(np.arange(0, len(prot_labels), step_y))
        ax.set_yticklabels([prot_labels[i] for i in range(0, len(prot_labels), step_y)], fontsize=8)
        ax.set_xticks(np.arange(0, len(pep_labels), step_x))
        ax.set_xticklabels([pep_labels[i] for i in range(0, len(pep_labels), step_x)], fontsize=8, rotation=90)
        ax.set_ylabel("Protein residues")
        ax.set_xlabel("Peptide residues")
    else:
        ax.set_yticks([]); ax.set_xticks([])
        ax.set_ylabel("Protein (len={})".format(diff.shape[0]))
        ax.set_xlabel("Peptide (len={})".format(diff.shape[1]))

    # Custom legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor="#d73027", label="Lost (ref=1 → dock=0)"),
                       Patch(facecolor="#f0f0f0", label="No contact / unchanged"),
                       Patch(facecolor="#1a9850", label="Gained (ref=0 → dock=1)")]
    ax.legend(handles=legend_elements, loc="upper right", fontsize=8, frameon=True)

    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


# ---------- End plotting helpers ----------

def main():

    args = _parse_args()

    if args.cutoff == -1:
        args.cutoff = 8.0 if args.use_ca else 5.0

    # Load
    ref = _load_structure(args.ref_pdb)
    dock = _load_structure(args.dock_pdb)
    refA, refB = _get_chain(ref, args.ref_protein_chain), _get_chain(ref, args.ref_peptide_chain)
    dockA, dockB = _get_chain(dock, args.dock_protein_chain), _get_chain(dock, args.dock_peptide_chain)


    print(args)
    print(f"Reference: {len(refA)} amino acids, {len(refB)} peptide residues")
    print(f"Docked:    {len(dockA)} amino acids, {len(dockB)} peptide residues")
   

    # Align docked protein to reference protein on CA atoms
    A1, A2 = _match_ca_atoms(refA, dockA)
    if len(A1) < 3:
        print("ERROR: Not enough matched Cα atoms to superimpose proteins.", file=sys.stderr)
        sys.exit(1)
    sup = Superimposer()
    sup.set_atoms(A1, A2)   # computes rot, tran to move A2->A1
    rot, tran = sup.rotran
    # apply to docked protein and peptide (in place)
    _apply_rot_trans_to_chain(dockA, rot, tran)
    _apply_rot_trans_to_chain(dockB, rot, tran)

    # Contact maps and distance matrices
    C_ref, D_ref, prot_labels, pep_labels = _build_contact_and_distance_matrices(
        refA, refB, cutoff=args.cutoff, use_ca=args.use_ca
    )
    C_dock, D_dock, _, _ = _build_contact_and_distance_matrices(
        dockA, dockB, cutoff=args.cutoff, use_ca=args.use_ca
    )

    # Metrics
    J = _jaccard(C_ref, C_dock)
    prec, rec, f1, tp, fp, fn = _precision_recall_f1(C_ref, C_dock)
    FNAT = rec  # CAPRI "fraction of native contacts"
    pcc, scc = _pearson_spearman_on_distances(D_ref, D_dock)

    # RMSD (peptide backbone) after protein alignment - using matched residues
    ref_pep_bb, dock_pep_bb = _match_backbone_atoms(refB, dockB)
    pep_bb_rmsd = _rmsd_atoms(ref_pep_bb, dock_pep_bb)

    # Interface RMSD on peptide backbone (native interface residues)
    _, pep_if_idx = _interface_indices_from_contacts(C_ref)
    
    interpretation = []
    
    if C_ref.sum() == 0:
        iRMSD = np.nan
        interpretation.append(
            "Reference has no peptide–protein contacts under this cutoff; contact-based metrics are not informative."
        )
    else:
        ref_if_bb = _backbone_atoms_on_res_indices(refB, pep_if_idx)
        dock_if_bb = _backbone_atoms_on_res_indices(dockB, pep_if_idx)
        iRMSD = _rmsd_atoms(ref_if_bb, dock_if_bb)

    lost_list, lost_more, gained_list, gained_more = _list_contact_differences(
        C_ref, C_dock, prot_labels, pep_labels
    )
    per_res = _per_residue_conservation(C_ref, C_dock, pep_labels)

    if np.isnan(pep_bb_rmsd):
        interpretation.append("Peptide RMSD could not be computed (insufficient matching atoms).")
    else:
        same_pose = (not np.isnan(iRMSD)) and iRMSD <= 2.0 and pep_bb_rmsd <= 2.5
        if same_pose and J >= 0.8 and FNAT >= 0.8:
            interpretation.append("Very likely SAME binding pocket and pose (high contact agreement, low iRMSD/RMSD).")
        elif (np.isnan(iRMSD) or iRMSD <= 4.0) and J >= 0.6 and FNAT >= 0.6 and pep_bb_rmsd <= 4.0:
            interpretation.append("Likely SAME pocket, somewhat different pose (moderate contact agreement).")
        elif J >= 0.3 or FNAT >= 0.3:
            interpretation.append("Possibly related pocket/contacts, but pose differs substantially.")
        else:
            interpretation.append("Likely DIFFERENT pocket or incorrect docking (low contact agreement).")

    # Report
    lines = []
    lines.append("=== Protein–Peptide Binding Mode Comparison ===\n")
    lines.append(f"Reference PDB: {args.ref_pdb}")
    lines.append(f"Docked   PDB: {args.dock_pdb}")
    lines.append(f"Chain mapping: Ref(Protein={args.ref_protein_chain}, Peptide={args.ref_peptide_chain}), Dock(Protein={args.dock_protein_chain}, Peptide={args.dock_peptide_chain})")
    lines.append(f"Contact definition: {'Cα–Cα' if args.use_ca else 'Heavy-atom min distance'} ≤ {args.cutoff:.2f} Å\n")

    n_ref = int(C_ref.sum()); n_dock = int(C_dock.sum())
    lines.append("— Contact Map Similarity —")
    lines.append(f"Native contacts (ref): {n_ref}")
    lines.append(f"Docked contacts      : {n_dock}")
    lines.append(f"Shared contacts (TP) : {tp}")
    lines.append(f"Jaccard              : {J:.3f}")
    lines.append(f"Precision            : {prec:.3f}")
    lines.append(f"Recall / FNAT        : {FNAT:.3f}")
    lines.append(f"F1                   : {f1:.3f}\n")

    lines.append("— Distance-Matrix Similarity —")
    lines.append(f"Pearson (dist)  : {pcc:.3f}" if not np.isnan(pcc) else "Pearson (dist)  : NA")
    lines.append(f"Spearman (dist) : {scc:.3f}\n" if not np.isnan(scc) else "Spearman (dist) : NA\n")

    lines.append("— Geometry (after protein alignment on Cα) —")
    lines.append(f"Peptide backbone RMSD (peptide ref={args.ref_peptide_chain}, dock={args.dock_peptide_chain} N/CA/C): {('NA' if np.isnan(pep_bb_rmsd) else f'{pep_bb_rmsd:.3f}')} Å")
    lines.append(f"Interface iRMSD (peptide ref={args.ref_peptide_chain}, dock={args.dock_peptide_chain} backbone on native interface): {('NA' if np.isnan(iRMSD) else f'{iRMSD:.3f}')} Å\n")

    lines.append("— Differences —")
    lines.append(f"Lost contacts (present in ref, absent in dock): {len(lost_list) + lost_more}")
    for s in lost_list: lines.append(f"  - {s}")
    if lost_more: lines.append(f"  ... and {lost_more} more")
    lines.append(f"Gained contacts (absent in ref, present in dock): {len(gained_list) + gained_more}")
    for s in gained_list: lines.append(f"  + {s}")
    if gained_more: lines.append(f"  ... and {gained_more} more")
    lines.append("")

    lines.append(f"— Per-Residue Contact Conservation (Peptide ref={args.ref_peptide_chain}, dock={args.dock_peptide_chain}) —")
    for label, frac in per_res:
        if frac is None:
            lines.append(f"  {label}: (no native contacts)")
        else:
            lines.append(f"  {label}: {frac:.2f}")
    lines.append("")

    lines.append("— Interpretation —")
    for s in interpretation:
        lines.append(f"* {s}")
    lines.append("")

    report = "\n".join(lines)

    # ---------- Save report ----------
    with open(args.out_prefix + "_report.txt", "w", encoding="utf-8") as f:
        f.write(report)
    print(f"Report written to {args.out_prefix}_report.txt")
    
    if args.print_report:
        print(report)

    # ---------- Save CSV ----------
    # Determine CSV filename
    csv_path = f"{args.out_prefix}_metrics.csv"
      
    # Ensure directory exists
    csv_dir = os.path.dirname(csv_path)
    if csv_dir and not os.path.exists(csv_dir):
        os.makedirs(csv_dir, exist_ok=True)
        
    with open(csv_path, "w", newline="", encoding="utf-8") as csvfile:
        writer = csv.writer(csvfile)
        # Contact metrics
        writer.writerow(["Reference Contacts", n_ref])
        writer.writerow(["Docked Contacts", n_dock])
        writer.writerow(["Shared Contacts (TP)", tp])
        writer.writerow(["False Positives (FP)", fp])
        writer.writerow(["False Negatives (FN)", fn])
        writer.writerow(["Jaccard", f"{J:.3f}"])
        writer.writerow(["Precision", f"{prec:.3f}"])
        writer.writerow(["Recall / FNAT", f"{FNAT:.3f}"])
        writer.writerow(["F1", f"{f1:.3f}"])
        writer.writerow(["Pearson (dist)", f"{pcc:.3f}" if not np.isnan(pcc) else "NA"])
        writer.writerow(["Spearman (dist)", f"{scc:.3f}" if not np.isnan(scc) else "NA"])  
        writer.writerow(["Peptide Backbone RMSD (Å)", f"{pep_bb_rmsd:.3f}" if not np.isnan(pep_bb_rmsd) else "NA"])
        writer.writerow(["Interface iRMSD (Å)", f"{iRMSD:.3f}" if not np.isnan(iRMSD) else "NA"])    
    print(f"CSV results written to {csv_path}")

    # ---------- Save figures ----------
    if args.save_images:
        fig_prefix = args.out_prefix

        # Ensure directory exists if prefix includes a path
        fig_dir = os.path.dirname(fig_prefix)
        if fig_dir and not os.path.exists(fig_dir):
            os.makedirs(fig_dir, exist_ok=True)

        ref_png  = f"{fig_prefix}_contact_ref.png"
        dock_png = f"{fig_prefix}_contact_dock.png"
        diff_png = f"{fig_prefix}_contact_diff.png"

        draw_labels = not args.no_labels
        _save_contact_matrix_png(
            C_ref, prot_labels, pep_labels, ref_png,
            title="Reference contact map (protein×peptide)",
            dpi=args.dpi, draw_labels=draw_labels
        )
        _save_contact_matrix_png(
            C_dock, prot_labels, pep_labels, dock_png,
            title="Docked contact map (protein×peptide)",
            dpi=args.dpi, draw_labels=draw_labels
        )
        _save_diff_matrix_png(
            C_ref, C_dock, diff_png,
            title="Difference map (gained/lost vs. reference)",
            dpi=args.dpi, draw_labels=draw_labels,
            prot_labels=prot_labels, pep_labels=pep_labels
        )
        print(f"Saved contact-map images:\n  {ref_png}\n  {dock_png}\n  {diff_png}")

if __name__ == "__main__":
    main()
