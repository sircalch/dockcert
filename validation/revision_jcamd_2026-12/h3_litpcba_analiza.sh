# LIT-PCBA enrichment: after h1_prepara_litpcba.py and h2_run_litpcba.ps1, copy each target's scores to _lit_scores/<TARGET>_scores.csv and run
mkdir -p _lit_scores; for t in PPARG TP53 ESR1_ant; do cp _litpcba/$t/scores.csv _lit_scores/${t}_scores.csv; done
python -I ../../validation/analyze_dude.py _lit_scores _lit_out
