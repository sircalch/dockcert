"""Supplementary Figure S1 (R1 minor 2): difference of each RMSD definition from the RDKit reference, per pose."""
import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.abspath(os.path.join(REPO, "..", "manuscripts", "04_dockcert", "v3_revision_JCAMD", "figures", "figS1_differences.pdf"))
P = list(csv.DictReader(open(os.path.join(REPO, "validation", "results", "astex_poses.csv"))))
ref = np.array([float(r["rmsd_rdkit"]) for r in P])
series = [("DockCert 1.1 (graph isomorphism)", "rmsd_dockcert", "#1b6ca8"),
          ("no symmetry correction", "rmsd_naive", "#d1495b"),
          ("per-element Hungarian (lower bound)", "rmsd_hung_lb", "#edae49"),
          ("DockCert 1.0.0 Hungarian, as called", "rmsd_hung_v100", "#6c757d")]
fig, axes = plt.subplots(1, 4, figsize=(11, 2.9), sharey=True)
for ax, (lab, col, c) in zip(axes, series):
    v = np.array([float(r[col]) if r[col] not in ("", "nan") else np.nan for r in P])
    ax.axhline(0, color="k", lw=0.6)
    ax.scatter(ref, v - ref, s=5, color=c, alpha=0.7, linewidths=0)
    ax.axvline(2, color="0.6", lw=0.6, ls=":")
    ax.set_title(lab, fontsize=7.5)
    ax.set_xlabel("RDKit RMSD (Å)", fontsize=8)
    ax.tick_params(labelsize=7)
axes[0].set_ylabel("RMSD $-$ RDKit RMSD (Å)", fontsize=8)
fig.tight_layout()
os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT)
print("saved", OUT, "| DockCert max |diff|:", np.nanmax(np.abs(np.array([float(r['rmsd_dockcert']) for r in P]) - ref)))
