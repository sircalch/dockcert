"""
Revision JCAMD (R1-8): repeat the coverage study with simulated scores rounded to a grid
(default 0.1 score units; the binormal scale has sd = 1, comparable to the spread of Vina scores in
kcal/mol), so that ties occur as they do in real Vina output. Same designs and same seeds as
validation/bootstrap_coverage.py and validation/auc_ci_coverage.py; population values are those of
the continuous model.

Usage: python a2_cobertura_redondeo.py OUT_CSV [--step 0.1] [--reps 300] [--workers 12]
"""
import argparse, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "validation"))
from dockcert.core.bootstrap import bootstrap_enrichment_ci        # noqa: E402
from dockcert.core.enrichment import calculate_roc_auc_ci          # noqa: E402
from bootstrap_coverage import population_values, KEYS             # noqa: E402


def draw(n_act, n_dec, mu, seed, step):
    rng = np.random.default_rng(seed)
    y = np.r_[np.ones(n_act, int), np.zeros(n_dec, int)]
    s = np.r_[rng.normal(-mu, 1, n_act), rng.normal(0, 1, n_dec)]
    if step > 0:
        s = np.round(s / step) * step
    return y, s


def one_rep(job):
    n_act, n_dec, mu, seed, step = job
    y, s = draw(n_act, n_dec, mu, seed, step)
    ci = bootstrap_enrichment_ci(y, s, n_resamples=1000, random_state=seed)
    out = {v: ci[k] for k, v in KEYS.items() if k in ci}
    auc, lo, hi = calculate_roc_auc_ci(y, s)
    out["auc_delong"] = (auc, lo, hi)
    out["tied_frac"] = 1.0 - len(np.unique(s)) / len(s)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_csv")
    ap.add_argument("--step", type=float, default=0.1)
    ap.add_argument("--reps", type=int, default=300)
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    rows = []
    for mu in (1.0, 2.0):
        for n_act in (20, 50, 100):
            n_dec = 50 * n_act
            truth = population_values(mu, n_act / (n_act + n_dec))
            truth["auc_delong"] = truth["auc"]
            jobs = [(n_act, n_dec, mu, 1000 * n_act + k, a.step) for k in range(a.reps)]
            with ProcessPoolExecutor(max_workers=a.workers) as ex:
                res = list(ex.map(one_rep, jobs, chunksize=4))
            tied = float(np.mean([r["tied_frac"] for r in res]))
            for key, tv in truth.items():
                est = np.array([r[key] for r in res])
                rows.append({"step": a.step, "mu": mu, "actives": n_act, "decoys": n_dec, "metric": key,
                             "true": tv, "mean_estimate": est[:, 0].mean(), "bias": est[:, 0].mean() - tv,
                             "coverage": float(np.mean((est[:, 1] <= tv) & (tv <= est[:, 2]))),
                             "median_width": float(np.median(est[:, 2] - est[:, 1])),
                             "mean_tied_fraction": tied, "reps": a.reps})
            print(pd.DataFrame(rows).tail(len(truth)).to_string(index=False), flush=True)
    pd.DataFrame(rows).to_csv(a.out_csv, index=False)


if __name__ == "__main__":
    main()
