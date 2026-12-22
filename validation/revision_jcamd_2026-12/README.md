# Additional analyses for the revision of the DockCert paper (December 2026)

Scripts and small result tables behind the additions made in response to the reviewers of
*Symmetry, ranking and uncertainty in docking benchmarks* (J Comput Aided Mol Des).
Everything here was run once, with the inputs described below; large inputs and docking outputs are not included.

| Script | What it does |
|---|---|
| `a1_automorfismos.py` | Graph automorphisms per ligand; success stratified by symmetry (`a1_*.csv`) |
| `a2_cobertura_redondeo.py` | Coverage study repeated with scores rounded to 0.1 kcal/mol |
| `b1_metal_cofactor.py` | Success with and without metal ions or organic cofactors |
| `b2_astex_redock_seed.py`, `b2_run_seeds.ps1`, `b2_analiza_semillas.py` | Redocking of the Astex set with ten Vina seeds |
| `c1_tablas_v3.py`, `c2_fig_diferencias.py` | Tables S2/S4 and Supplementary Figure S1 |
| `d1_aguas_resolucion.py` | Bridging waters near the ligand and resolution strata |
| `f1_prepara_smina.py`, `f3_smina_vs_vina.py` | Second scoring function (smina, Vinardo) on the same complexes |
| `f2_caracterizacion_rcsb.py` | Quantitative description of the 85 complexes (Pfam, organisms, EC, size) |
| `f4_posebusters*.py/json` | PoseBusters benchmark set (428 complexes) |
| `g1_kainato_carboxilato.py` | Kainate redocked with charged groups |
| `g2_vo4_1yv3.py` | 1YV3 without the vanadate oxygens |
| `h1_prepara_litpcba.py`, `h2_run_litpcba.ps1`, `h3_litpcba_analiza.sh` | Three LIT-PCBA targets |

Paths are relative to this folder. Inputs to download separately: the Astex Diverse Set, the PoseBusters benchmark set,
the LIT-PCBA targets (ESR1_ant, TP53, PPARG), AutoDock Vina 1.2.7 and smina. Some scripts have Spanish names and comments.
