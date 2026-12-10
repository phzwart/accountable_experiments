"""
Does a heteroskedastic acceptance metric move the skip errors of the synthetic map?

Four interpolation claims on the full profile, each scaled to equal difficulty (15 % of the sites on
guaranteed levels fail when predicted from all design sites of the coarser levels, as in the metric
study of SI 6), then run as campaigns: interpolation claim only, joint-threshold (nested) path,
natural-neighbour interpolation, budget 0.20 at confidence 0.80, as in SI 6.

    profile         |I_hat - I| <= a + b |I|                       (the record's form; tolerance from the truth)
    profile, pred.  |I_hat - I| <= sqrt(a^2 + (b I_hat)^2)          (tolerance from the prediction)
    shift-aware     |I_hat - I| <= sqrt(a^2 + (b I_hat)^2 + (s dI_hat/dln q)^2)
    Kratky W1       W1 along ln q of I q^2 (normalised) <= w, and |dQ| <= r Q for the Kratky invariant Q

    python -m experiments.analysis.metric_hetero 50
"""
from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from accountable import AccuracyCriterion, SpectrumRoute, run_campaign
from accountable.campaign import INTERP
from accountable.sibson import interpolate
from accountable.tails import worst_case_tail
from experiments.study import _load

OUTD = Path("results/analysis/metric_hetero")
EPS, CONF = 0.20, 0.80
TARGET_FAIL = 0.15

# Ratios before matching (the matching step sets the overall size). Shift term: a relative shift in q
# of twice the relative intensity tolerance (s = 2b), with s = b and s = 5b as a sensitivity check. W1: 1 % in ln q against 5 % on the invariant.
A0, B0, S0 = 0.01, 0.01, 0.02
W0, R0 = 0.01, 0.05


def base_criteria(q):
    return {
        "profile": AccuracyCriterion(kind="envelope", rtol=B0, atol=A0),
        "profile, tolerance from prediction": AccuracyCriterion(kind="hetero", q=q, rtol=B0, atol=A0, shift_rel=0.0),
        "shift-aware profile": AccuracyCriterion(kind="hetero", q=q, rtol=B0, atol=A0, shift_rel=S0),
        "shift-aware, s = b": AccuracyCriterion(kind="hetero", q=q, rtol=B0, atol=A0, shift_rel=B0),
        "shift-aware, s = 5b": AccuracyCriterion(kind="hetero", q=q, rtol=B0, atol=A0, shift_rel=5 * B0),
        "Kratky W1 and invariant": AccuracyCriterion(kind="w1", q=q, w1_tol=W0, rtol=R0),
    }


def scaled(crit, f):
    return replace(crit, rtol=crit.rtol * f, atol=crit.atol * f, shift_rel=crit.shift_rel * f,
                   w1_tol=crit.w1_tol * f)


def level_scores(ds, crit):
    cand = np.asarray(ds.candidate, bool)
    lev = np.asarray(ds.levels)
    P = np.asarray(ds.points, float)
    out = []
    for L in np.unique(lev[cand & (lev > 2)]):
        src = np.flatnonzero(cand & (lev < L))
        qi = np.flatnonzero(cand & (lev == L))
        Ih = interpolate(P[src], ds.oracle.truth(src), P[qi], images=getattr(ds, "images", None), method="watson")
        out.append(np.asarray(crit.stats(ds.oracle.truth(qi), Ih)["score"], float))
    s = np.concatenate(out)
    return np.where(np.isfinite(s), s, 1e6)


def matched(ds, crit):
    """Scale every tolerance of crit so that TARGET_FAIL of the sites on guaranteed levels fail. Scores
    scale as 1/f for every kind used here, so one step suffices; the result is checked afterwards."""
    f = max(float(np.quantile(level_scores(ds, crit), 1 - TARGET_FAIL)), 1e-9)
    return scaled(crit, f), f


_C = {}


def setup():
    if "ds" not in _C:
        A, ds = _load("synthetic_saxs")
        crits, info = {}, {}
        for k, c in base_criteria(ds.axis).items():
            m, f = matched(ds, c)
            crits[k] = m
            info[k] = dict(factor=f, fail_share=float(np.mean(level_scores(ds, m) > 1.0)),
                           rtol=m.rtol, atol=m.atol, shift_rel=m.shift_rel, w1_tol=m.w1_tol)
        cand = np.flatnonzero(ds.candidate)
        P = np.asarray(ds.points, float)[cand]
        ph = np.asarray(ds.meta["phase"])[cand]
        _, nn = cKDTree(P).query(P, k=7)
        _C.update(A=A, ds=ds, crits=crits, info=info, cand=cand, nn=nn,
                  bnd=(ph[nn[:, 1:]] != ph[:, None]).any(1))
    return _C


def one(args):
    metric, seed = args
    C = setup()
    A, ds, crit = C["A"], C["ds"], C["crits"][metric]
    cfg = A.config(ds, target="envelope", mode="interp", policy="nested_path", eps=EPS, confidence=CONF,
                   seed=seed, nn_method="watson")
    images = getattr(cfg.predictor, "images", None)
    cfg.criterion = crit
    cfg.predictor = SpectrumRoute(crit, images=images, nn_method="watson")
    cfg.final_labels = False
    cfg.post_labels = False
    res = run_campaign(ds, cfg)
    ci, nn, bnd = C["cand"], C["nn"], C["bnd"]
    lev = np.asarray(ds.levels)[ci]
    fail = np.asarray(res.fail_prior, bool)[ci]
    sk = np.asarray(res.skipped, bool)[ci]
    reason = np.asarray(res.reason).astype(str)[ci]
    cal = np.asarray(res.is_cal, bool)[ci]
    wrong = sk & (reason == "interpolable") & fail
    nocl = reason == "no_certificate"
    guaranteed = lev > 2
    checks = []
    for lv in res.per_level:
        if lv.get("empty"):
            continue
        k = lv["certificates"][INTERP]["k"]
        checks.append(dict(L=int(lv["L"]), picked=float(worst_case_tail(k, EPS, lv["n_cal"], lv["n_level"], "hypergeometric")),
                           rate=float(lv["level"]["E_rate"]), exceeded=bool(lv["level"]["E_rate"] > EPS + 1e-12)))

    def neigh_share(mask):
        return float(np.mean(mask[nn[mask, 1:]].any(1))) if mask.sum() else np.nan
    rng = np.random.default_rng(seed)
    obs = neigh_share(wrong)
    ref = (np.nanmean([neigh_share(np.isin(np.arange(len(wrong)), rng.choice(np.flatnonzero(sk), wrong.sum(), replace=False)))
                       for _ in range(20)]) if wrong.sum() and sk.sum() >= wrong.sum() else np.nan)
    row = dict(metric=metric, seed=seed, measured=int((~sk).sum()), n=int(len(ci)),
               fail_share=float(fail[guaranteed].mean()), wrong=int(wrong.sum()),
               wrong_share=float(wrong.sum() / guaranteed.sum()),
               wrong_at_boundary=float(bnd[wrong].mean()) if wrong.any() else np.nan,
               nocl_at_boundary=float(bnd[nocl].mean()) if nocl.any() else np.nan,
               boundary_share_sites=float(bnd[guaranteed].mean()),
               clump_obs=obs, clump_ref=float(ref), checks=checks)
    return row, ~sk, wrong, fail


def main(n=50, workers=1, metrics=None):
    """Campaigns run one after another in this process: forked workers ran about ten times slower here,
    which points at the threaded neighbour-weight code not surviving a fork. Rows are appended as they
    finish, so an interrupted run resumes where it stopped."""
    OUTD.mkdir(parents=True, exist_ok=True)
    C = setup()
    (OUTD / "criteria.json").write_text(json.dumps(C["info"], indent=1))
    metrics = list(C["crits"]) if metrics is None else list(metrics)
    rows_f = OUTD / "campaigns.jsonl"
    done = set()
    if rows_f.exists():
        for line in rows_f.read_text().splitlines():
            r = json.loads(line)
            done.add((r["metric"], r["seed"]))
    for m in metrics:
        for s in range(n):
            if (m, s) in done:
                continue
            row, meas, wrong, fail = one((m, s))
            np.savez_compressed(OUTD / f"masks_{metrics.index(m)}_{s:03d}.npz", measured=meas, wrong=wrong, fail=fail)
            with open(rows_f, "a") as fh:
                fh.write(json.dumps(row) + "\n")
    collect(n, metrics)


def collect(n, metrics):
    C = setup()
    arrays = {}
    for k, m in enumerate(metrics):
        ms = [np.load(OUTD / f"masks_{k}_{s:03d}.npz") for s in range(n)]
        for key in ("measured", "wrong", "fail"):
            arrays[f"{key}_{k}"] = np.mean([d[key] for d in ms], 0)
    np.savez_compressed(OUTD / "site_frequencies.npz", metrics=np.array(metrics),
                        points=np.asarray(C["ds"].points, float)[C["cand"]], boundary=C["bnd"],
                        levels=np.asarray(C["ds"].levels)[C["cand"]], n_campaigns=n, **arrays)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 50)
