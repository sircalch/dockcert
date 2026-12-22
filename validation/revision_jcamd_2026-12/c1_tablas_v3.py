"""
Builds the table changes of the JCAMD revision (v3) from the analysis outputs. Writes into
manuscripts/04_dockcert/v3_revision_JCAMD/tables/. Does not touch the submitted version (v2).

 - table_astex.tex          : header "best of up to 9 poses" (consistent with Fig. 2 caption)
 - table_s_astex.tex        : adds the number of automorphisms of every ligand (R2-9)
 - table_coverage_rounded.tex: coverage without / with scores rounded to 0.1 (R1-8)
"""
import csv, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
V3 = os.path.abspath(os.path.join(REPO, "..", "manuscripts", "04_dockcert", "v3_revision_JCAMD", "tables"))
V2 = os.path.abspath(os.path.join(REPO, "..", "manuscripts", "04_dockcert", "v2", "submission", "tables"))
assert os.path.isdir(V3) and os.path.isdir(V2), (V3, V2)


def read(p):
    return open(p, encoding="utf-8").read()


def write(p, s):
    open(p, "w", encoding="utf-8", newline="\n").write(s)


# 1. Table 1 header
t = read(os.path.join(V2, "table_astex.tex"))
assert "best of 9 poses" in t
write(os.path.join(V3, "table_astex.tex"), t.replace("best of 9 poses", "best of up to 9 poses"))

# 2. Table S2 with automorphisms
aut = {r["id"]: r["n_aut"] for r in csv.DictReader(open(os.path.join(HERE, "a1_automorfismos_por_complejo.csv")))}
import collections
poses_by_id = collections.defaultdict(list)
for p in csv.DictReader(open(os.path.join(REPO, "validation", "results", "astex_poses.csv"))):
    poses_by_id[p["id"]].append(p)
t = read(os.path.join(V2, "table_s_astex.tex"))
t = t.replace(r"\begin{longtable}{lrrrrrrrp{2.6cm}}", r"\begin{longtable}{lrrrrrrrrp{2.6cm}}")
t = t.replace("Complex & RDKit & DockCert & naive & Hung.\\ LB & best & poses & score & heterogens \\\\",
              "Complex & RDKit & DockCert & naive & Hung.\\ LB & best & poses & aut. & score & heterogens \\\\")
t = t.replace("best RMSD over all poses", "best DockCert RMSD over all poses")
t = t.replace("number of poses, Vina score",
              "number of poses, number of automorphisms of the heavy-atom graph of the ligand (aut.), Vina score")
out, n = [], 0
for line in t.splitlines():
    m = re.match(r"^(\w{4}\\_\w{3}) & (.*) \\\\$", line)
    if m:
        cid = m.group(1).replace("\\_", "_")
        f = m.group(2).split(" & ")
        assert len(f) == 8, line                    # RDKit, DockCert, naive, LB, best, poses, score, heterogens
        f.insert(6, aut[cid])
        # 'best' in the submitted table was the minimum of the RDKit RMSD; make it the minimum of the DockCert
        # RMSD (same column family as 'DockCert'). Differs only for 1TT1_KAI (2.39 -> 2.28), the kainate case.
        f[4] = f"{min(float(p['rmsd_dockcert']) for p in poses_by_id[cid]):.2f}"
        line = m.group(1) + " & " + " & ".join(f) + " \\\\"
        n += 1
    out.append(line)
assert n == 85, n
write(os.path.join(V3, "table_s_astex.tex"), "\n".join(out) + "\n")

# 3. Coverage with and without rounding
old = {(r["mu"], r["actives"], r["metric"]): float(r["coverage"])
       for r in csv.DictReader(open(os.path.join(REPO, "validation", "results", "bootstrap_coverage.csv")))}
oldd = {(r["mu"], r["actives"]): float(r["coverage"])
        for r in csv.DictReader(open(os.path.join(REPO, "validation", "results", "auc_ci_coverage.csv")))}
new = {(r["mu"], r["actives"], r["metric"]): float(r["coverage"])
       for r in csv.DictReader(open(os.path.join(HERE, "a2_cobertura_redondeo_0.1.csv")))}
tied = {r["actives"]: float(r["mean_tied_fraction"])
        for r in csv.DictReader(open(os.path.join(HERE, "a2_cobertura_redondeo_0.1.csv")))}
names = [("auc", "ROC-AUC (bootstrap)"), ("auc_delong", "ROC-AUC (DeLong, logit)"), ("bedroc20", r"BEDROC ($\alpha=20$)"),
         ("ef1", r"EF$_{1\%}$"), ("ef5", r"EF$_{5\%}$")]
rows = [r"\begin{tabular}{llrrr}", r"\toprule",
        r"$\mu$ & metric & 20 actives & 50 actives & 100 actives \\", r"\midrule"]
maxdiff = 0.0
for mu in ("1.0", "2.0"):
    for key, label in names:
        cells = []
        for a in ("20", "50", "100"):
            o = oldd[(mu, a)] if key == "auc_delong" else old[(mu, a, key)]
            nn = new[(mu, a, key)]
            maxdiff = max(maxdiff, abs(o - nn))
            cells.append(f"{o:.3f} / {nn:.3f}")
        rows.append(f"{int(float(mu))} & {label} & " + " & ".join(cells) + r" \\")
    if mu == "1.0":
        rows.append(r"\midrule")
rows += [r"\bottomrule", r"\end{tabular}"]
write(os.path.join(V3, "table_coverage_rounded.tex"), "\n".join(rows) + "\n")
print("S2 rows:", n, "| max |coverage difference|:", round(maxdiff, 3),
      "| mean tied fraction by actives:", {k: round(v, 2) for k, v in tied.items()})
