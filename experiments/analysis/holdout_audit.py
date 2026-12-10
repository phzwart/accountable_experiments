"""
Held-out audit drawn before the campaign.

    python -m experiments.analysis.holdout_audit run [n] [keys...]   # campaigns, resumable by seed
    python -m experiments.analysis.holdout_audit collect             # summary table

Before each campaign, n_a sites are drawn uniformly from the sites of the guaranteed levels (levels above
the seed) and removed from the campaign: they enter no level population, no fit, no calibration draw and no
decision. After the last level, the final map predicts every skipped site and every audit site from all
measured sites, with the row's predictor and acceptance metric. The audit failures f give the exact
hypergeometric upper limit U on the number of wrong sites among the N sites of the guaranteed levels
(audit sites included). The target is K, the number of skipped sites the delivered map gets wrong.
The bound is checked for coverage, K <= U, over campaigns, each with its own audit draw.

For comparison, the same campaign also gets the end-of-run audit of Section 3.6: n_a sites drawn uniformly
from its skipped sites, bounding K among the N_s skipped sites.

Results go to results/analysis/holdout_audit/.
"""
from __future__ import annotations

import dataclasses
import json
import sys
import time
from pathlib import Path

import numpy as np

from accountable.campaign import run_campaign
from experiments.record import build
from experiments.revision2 import ROWS, upper_count

OUT = Path("results/analysis/holdout_audit")
N_AUDIT = 100
CONFS = (0.80, 0.95)


def one(key: str, seed: int, cache: dict) -> dict:
    row = ROWS[key]
    ds, cfg, _ = build(row, seed, cache)
    cfg.final_labels = False
    cfg.post_labels = False
    seed_level = int(cfg.seed_level)
    guaranteed = ds.candidate & (ds.levels > seed_level)
    G = np.flatnonzero(guaranteed)
    rng = np.random.default_rng(10_000 + seed)
    audit = rng.choice(G, size=N_AUDIT, replace=False)

    cand = ds.candidate.copy()
    cand[audit] = False
    ds_run = dataclasses.replace(ds, candidate=cand)
    t0 = time.time()
    res = run_campaign(ds_run, cfg)
    secs = time.time() - t0

    truth = ds.oracle.truth(np.arange(ds.n))
    meas = res.measured.astype(bool)
    skipped = res.skipped.astype(bool) & guaranteed
    Q = np.concatenate([np.flatnonzero(skipped), audit])
    mean = cfg.predictor.predict(ds.points[meas], truth[meas], ds.points[Q])
    wrong = np.asarray(cfg.criterion.stats(truth[Q], mean)["outside_mean"], bool)
    n_skip = int(skipped.sum())
    w_skip, w_audit = wrong[:n_skip], wrong[n_skip:]
    K = int(w_skip.sum())
    f = int(w_audit.sum())
    N = int(guaranteed.sum())

    out = dict(key=key, row=row, seed=seed, seconds=round(secs, 1), n_audit=N_AUDIT, N=N, N_skipped=n_skip,
               n_measured=int(meas.sum()), K=K, f_holdout=f, K_share=K / N)
    rng_end = np.random.default_rng(20_000 + seed)
    pick = rng_end.choice(n_skip, size=min(N_AUDIT, n_skip), replace=False) if n_skip else np.array([], int)
    f_end = int(w_skip[pick].sum())
    out["f_end"] = f_end
    for c in CONFS:
        u = upper_count(N, N_AUDIT, f, 1 - c)
        u_end = upper_count(n_skip, len(pick), f_end, 1 - c) if n_skip else 0
        out[f"U_holdout_c{c:.2f}"] = u
        out[f"U_end_c{c:.2f}"] = u_end
        out[f"cov_holdout_c{c:.2f}"] = bool(K <= u)
        out[f"cov_end_c{c:.2f}"] = bool(K <= u_end)
    return out


def run(n: int = 100, keys=("syn", "nacl", "ir")):
    OUT.mkdir(parents=True, exist_ok=True)
    cache: dict = {}
    for key in keys:
        f = OUT / f"{key}.jsonl"
        done = {json.loads(l)["seed"] for l in f.open()} if f.exists() else set()
        for seed in range(n):
            if seed in done:
                continue
            r = one(key, seed, cache)
            with f.open("a") as fh:
                fh.write(json.dumps(r) + "\n")
            print(key, seed, r["n_measured"], r["K"], r["f_holdout"], r["seconds"], flush=True)


def collect():
    from experiments.revision2 import OUT as REV2
    rev = json.loads((REV2 / "audit.json").read_text()) if (REV2 / "audit.json").exists() else {}
    rows = []
    for key in ("ir", "nacl", "syn"):
        f = OUT / f"{key}.jsonl"
        if not f.exists():
            continue
        R = [json.loads(l) for l in f.open()]
        d = dict(key=key, campaigns=len(R), N=R[0]["N"], measured=float(np.mean([r["n_measured"] for r in R])),
                 measured_sd=float(np.std([r["n_measured"] for r in R])),
                 true_share=float(np.mean([r["K_share"] for r in R])))
        for c in CONFS:
            for kind in ("holdout", "end"):
                cov = np.array([r[f"cov_{kind}_c{c:.2f}"] for r in R])
                bnd = np.array([r[f"U_{kind}_c{c:.2f}"] / r["N"] for r in R])
                d[f"{kind}_c{c:.2f}_coverage"] = float(cov.mean())
                d[f"{kind}_c{c:.2f}_bound_share"] = float(bnd.mean())
        rows.append(d)
    (OUT / "summary.json").write_text(json.dumps(rows, indent=1))
    for d in rows:
        print(json.dumps(d))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "run":
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 100
        keys = tuple(sys.argv[3:]) or ("syn", "nacl", "ir")
        run(n, keys)
    elif cmd == "collect":
        collect()
