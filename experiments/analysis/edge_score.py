"""
Neighbour leave-one-out edge score on the synthetic SAXS map.

    python -m experiments.analysis.edge_score run [n] [scores...]   # campaigns, resumable by seed
    python -m experiments.analysis.edge_score collect               # summary table

The score of a site s is T(s), the largest leave-one-out residual among the
natural neighbours of s in the measured set. A neighbour j is predicted from
the measured set without j, with the campaign's own interpolator, and its
residual is the acceptance criterion's score (1 = at tolerance). T uses
measured spectra only, so it is frozen before each level's calibration draw
and plugs into the campaign as any other score; the guarantee is unchanged.

Scores compared, all on row syn_env_nested_watson (envelope tolerance,
nested path, budget 0.10, confidence 0.80, 40 calibration sites):

    logistic   the row's own score (logistic on neighbour disagreement)
    loo_max    T(s), largest neighbour residual
    loo_2nd    second-largest neighbour residual (one noisy neighbour cannot fire it)
    loo_2nd_mondrian
               loo_2nd with the level split before the draw into rough (T > 1, some
               neighbour fails its own leave-one-out test) and smooth sites; the row's
               policy runs in each stratum on the calibration sites that fall in it,
               so the budget holds in the rough region by itself
    loo_2nd_alpha_mondrian_joint
               as above with each neighbour residual projected one level finer by its
               own contraction from the previous level (local regularity)
    loo_2nd_mondrian_joint
               as above with failure probability delta/2 per stratum, so both strata,
               and with them the level, hold together at the row's confidence

For each campaign: sites measured, skipped sites the final map gets wrong
(over the guaranteed levels), the per-level error shares, and how far each
wrong skipped site lies from the nearest phase boundary or composition edge.
Results go to results/analysis/edge_score/.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from accountable.campaign import run_campaign
from accountable.criteria import slice_desc
from accountable.scores import Score
from accountable.sibson import neighbour_weights
from experiments.record import build

OUT = Path("results/analysis/edge_score")
ROW = "syn_env_nested_watson"
SCORES = ("logistic", "loo_max", "loo_2nd", "loo_2nd_mondrian", "loo_2nd_mondrian_joint", "loo_2nd_alpha_mondrian_joint")
RHO_MIN = 0.25     # smallest contraction of a residual per level step credited to smoothness
ROUGH_CUT = 1.0     # T > 1: some neighbour fails its own leave-one-out test at tolerance


class NeighbourLOOScore(Score):
    """Largest (or k-th largest) leave-one-out residual among a site's natural neighbours."""

    def __init__(self, rank: int = 1):
        self.rank = int(rank)
        self.name = "loo_max" if self.rank == 1 else f"loo_rank{self.rank}"

    def fit(self, ms):
        self._ms = ms
        self._r = {}
        if ms.criterion.is_peak and ms.desc is None:
            self._desc = ms.criterion.descriptors(ms.I)
        else:
            self._desc = ms.desc

    def _residual(self, j: int) -> float:
        if j in self._r:
            return self._r[j]
        ms = self._ms
        n = len(ms.P)
        mask = np.ones(n, bool)
        mask[j] = False
        W = neighbour_weights(ms.P[mask], ms.P[j:j + 1], images=ms.images,
                              k_fallback=ms.k_fallback, method=ms.nn_method)
        I_hat = W.apply(ms.I[mask])
        desc = slice_desc(self._desc, slice(j, j + 1)) if self._desc is not None else None
        r = float(np.asarray(ms.criterion.stats(ms.I[j:j + 1], I_hat, desc_true=desc)["score"])[0])
        self._r[j] = r
        return r

    def score(self, points):
        ms = self._ms
        points = np.atleast_2d(np.asarray(points, float))
        if len(ms.P) < 4 or len(points) == 0:
            return np.zeros(len(points))
        W = neighbour_weights(ms.P, points, images=ms.images, k_fallback=ms.k_fallback,
                              method=ms.nn_method)
        out = np.zeros(len(points))
        for i, keys in enumerate(W.keys):
            # neighbour keys index the measured set; symmetry images may repeat a key
            r = np.sort([self._residual(int(j)) for j in set(int(k) for k in keys)])[::-1]
            out[i] = r[min(self.rank, len(r)) - 1]
        return out


class MondrianPolicy:
    """
    The row's policy applied separately in each stratum of a level.

    A site is rough when its frozen score exceeds ``cut`` and smooth otherwise;
    the split is fixed before the calibration draw. Given the number of
    calibration sites that fall in a stratum, they are a uniform draw from it,
    so the base policy's bound holds in each stratum with its own count. A
    stratum with too few calibration sites for its budget skips nothing.
    """

    def __init__(self, base, name: str, cut: float, split_confidence: bool = False):
        import copy
        self.name, self.cut = name, float(cut)
        self.confidence = base.confidence
        self.split_confidence = bool(split_confidence)
        self.base = copy.copy(base)
        if self.split_confidence:
            # delta/2 per stratum: both strata hold together with probability >= 1 - delta,
            # and two strata within budget put the whole level within budget.
            self.base.confidence = 1.0 - (1.0 - base.confidence) / 2.0
        self.policy_name = "mondrian_" + getattr(base, "policy_name", "policy")

    def describe(self):
        return dict(policy=self.policy_name, cut=self.cut, split_confidence=self.split_confidence,
                    base=self.base.describe())

    def decide(self, level):
        from accountable.policies import LevelData, PolicyDecision
        s = np.asarray(level.scores[self.name], float)
        rough = ~(s <= self.cut)
        names = list(level.scores)
        cov = {n: np.zeros(level.n_level, bool) for n in names}
        thr, ks, notes, guar = {}, {}, {}, []
        for tag, sel in (("smooth", ~rough), ("rough", rough)):
            where = np.flatnonzero(sel)
            if len(where) == 0:
                continue
            pos = -np.ones(level.n_level, int)
            pos[where] = np.arange(len(where))
            in_cal = sel[level.cal]
            sub = LevelData(n_level=len(where),
                            scores={n: np.asarray(level.scores[n], float)[where] for n in names},
                            cal=pos[level.cal[in_cal]],
                            bad={n: np.asarray(level.bad[n], bool)[in_cal] for n in names},
                            caps=level.caps)
            if sub.m == 0:
                notes[tag] = "no calibration site: measure all"
                continue
            d = self.base.decide(sub)
            for n in names:
                cov[n][where] = d.covers[n]
                ks[f"{n}_{tag}"] = d.k[n]
            notes[tag] = f"n={len(where)} m={sub.m} k={d.k[names[0]]}"
            guar += d.guarantees
        for n in names:
            c = cov[n]
            thr[n] = float(np.max(s[c])) if c.any() else float("-inf")
        return PolicyDecision(cov, thr, {n: max([v for k_, v in ks.items() if k_.startswith(n)] or [-1])
                                         for n in names}, guar, notes=notes)


class ContractedLOOScore(NeighbourLOOScore):
    """
    Second-largest neighbour residual, each projected one level finer.

    A neighbour j has its leave-one-out residual r_j on the measured set and
    r'_j on the measured set without the finest level present. The ratio
    rho_j = r_j / r'_j estimates how much the residual shrinks per level step:
    near 1 at a jump, below 1 where the field is resolved. The projected
    residual is r_j * clip(rho_j, RHO_MIN, 1), a Richardson-style correction
    by the local regularity of the field.
    """

    def __init__(self, level_of: dict, rank: int = 2, rho_min: float = RHO_MIN):
        super().__init__(rank)
        self.level_of = level_of
        self.rho_min = float(rho_min)
        self.name = "loo_contracted"

    def fit(self, ms):
        super().fit(ms)
        lev = np.array([self.level_of[tuple(np.round(p, 10))] for p in ms.P])
        self._lev = lev
        self._coarse = lev < lev.max()
        self._rc = {}

    def _coarse_residual(self, j: int) -> float:
        if j in self._rc:
            return self._rc[j]
        ms = self._ms
        mask = self._coarse.copy()
        mask[j] = False
        if mask.sum() < 4:
            self._rc[j] = np.nan
            return np.nan
        W = neighbour_weights(ms.P[mask], ms.P[j:j + 1], images=ms.images,
                              k_fallback=ms.k_fallback, method=ms.nn_method)
        I_hat = W.apply(ms.I[mask])
        desc = slice_desc(self._desc, slice(j, j + 1)) if self._desc is not None else None
        r = float(np.asarray(ms.criterion.stats(ms.I[j:j + 1], I_hat, desc_true=desc)["score"])[0])
        self._rc[j] = r
        return r

    def _projected(self, j: int) -> float:
        r = self._residual(j)
        rc = self._coarse_residual(j)
        if not np.isfinite(rc) or rc <= 0:
            return r
        return r * float(np.clip(r / rc, self.rho_min, 1.0))

    def score(self, points):
        ms = self._ms
        points = np.atleast_2d(np.asarray(points, float))
        if len(ms.P) < 4 or len(points) == 0:
            return np.zeros(len(points))
        W = neighbour_weights(ms.P, points, images=ms.images, k_fallback=ms.k_fallback,
                              method=ms.nn_method)
        out = np.zeros(len(points))
        for i, keys in enumerate(W.keys):
            r = np.sort([self._projected(int(j)) for j in set(int(k) for k in keys)])[::-1]
            out[i] = r[min(self.rank, len(r)) - 1]
        return out


def boundary_distance(points: np.ndarray) -> np.ndarray:
    """Distance from each composition to the nearest phase boundary or edge of the triangle."""
    from experiments.synthetic_saxs.forward import classify
    g = np.linspace(0, 1, 1201)
    X, Y = np.meshgrid(g, g)
    lab = classify(X, Y)
    edge = np.zeros_like(lab, bool)
    edge[:, 1:] |= lab[:, 1:] != lab[:, :-1]
    edge[:, :-1] |= lab[:, 1:] != lab[:, :-1]
    edge[1:, :] |= lab[1:, :] != lab[:-1, :]
    edge[:-1, :] |= lab[1:, :] != lab[:-1, :]
    edge[0, :] = True                      # y = 0
    edge[:, 0] = True                      # x = 0
    edge &= lab >= 0
    pts = np.column_stack([X[edge], Y[edge]])
    d, _ = cKDTree(pts).query(points[:, :2])
    return d


def one(score_name: str, seed: int, cache: dict) -> dict:
    ds, cfg, _ = build(ROW, seed, cache)
    cfg.final_labels = False
    cfg.post_labels = False
    if score_name.startswith("loo_2nd_alpha"):
        level_of = {tuple(np.round(p, 10)): int(L) for p, L in zip(ds.points, ds.levels)}
        cfg.certificates[0].score = ContractedLOOScore(level_of)
    elif score_name != "logistic":
        rank = {"loo_max": 1, "loo_2nd": 2, "loo_2nd_mondrian": 2, "loo_2nd_mondrian_joint": 2}[score_name]
        cfg.certificates[0].score = NeighbourLOOScore(rank)
    if "_mondrian" in score_name:
        cfg.policy = MondrianPolicy(cfg.policy, cfg.certificates[0].name, ROUGH_CUT,
                                    split_confidence=score_name.endswith("_joint"))
    seed_level = int(cfg.seed_level)
    guaranteed = ds.candidate & (ds.levels > seed_level)
    t0 = time.time()
    res = run_campaign(ds, cfg)
    secs = time.time() - t0

    truth = ds.oracle.truth(np.arange(ds.n))
    meas = res.measured.astype(bool)
    skipped = res.skipped.astype(bool) & guaranteed
    Q = np.flatnonzero(skipped)
    mean = cfg.predictor.predict(ds.points[meas], truth[meas], ds.points[Q])
    wrong = np.asarray(cfg.criterion.stats(truth[Q], mean)["outside_mean"], bool)

    if "dist" not in cache:
        cache["dist"] = boundary_distance(ds.points)
        P = ds.points[guaranteed]
        dnn, _ = cKDTree(P).query(P, k=2)
        cache["spacing"] = float(np.median(dnn[:, 1]))
    dist = cache["dist"] / cache["spacing"]

    lev = ds.levels
    per_level = {}
    for L in np.unique(lev[guaranteed]):
        inL = guaranteed & (lev == L)
        wL = np.zeros(ds.n, bool)
        wL[Q[wrong]] = True
        per_level[int(L)] = dict(N=int(inL.sum()), skipped=int((skipped & inL).sum()),
                                 wrong=int((wL & inL).sum()))
    T = np.asarray(res.scores[cfg.certificates[0].name], float)
    rough = guaranteed & ~(T <= ROUGH_CUT) if score_name != "logistic" else np.zeros(ds.n, bool)
    wrong_frozen = res.skipped.astype(bool) & res.fail_prior.astype(bool)
    strata = {}
    for L in np.unique(lev[guaranteed]):
        for tag, sel in (("smooth", guaranteed & ~rough), ("rough", rough)):
            inL = sel & (lev == L)
            if inL.sum():
                strata[f"{int(L)}_{tag}"] = dict(N=int(inL.sum()), skipped=int((skipped & inL).sum()),
                                                 wrong=int((wrong_frozen & inL).sum()))
    near = dist <= 2.0
    return dict(score=score_name, seed=seed, seconds=round(secs, 1), N=int(guaranteed.sum()),
                n_measured=int(meas.sum()), n_measured_guaranteed=int((meas & guaranteed).sum()),
                N_skipped=int(skipped.sum()), K=int(wrong.sum()),
                K_near=int(wrong[near[Q]].sum()), skipped_near=int(skipped[near].sum()),
                N_near=int((guaranteed & near).sum()),
                max_level_share=max(v["wrong"] / v["N"] for v in per_level.values()),
                N_rough=int(rough.sum()), rough_near=int((rough & near).sum()),
                K_rough=int(wrong[rough[Q]].sum()), skipped_rough=int((skipped & rough).sum()),
                per_level=per_level, strata=strata)


def run(n: int = 50, scores=SCORES):
    OUT.mkdir(parents=True, exist_ok=True)
    cache: dict = {}
    for seed in range(n):
        for s in scores:
            f = OUT / f"{s}.jsonl"
            done = {json.loads(l)["seed"] for l in f.open()} if f.exists() else set()
            if seed in done:
                continue
            r = one(s, seed, cache)
            with f.open("a") as fh:
                fh.write(json.dumps(r) + "\n")
            print(s, seed, r["n_measured"], r["K"], r["K_near"], r["seconds"], flush=True)


def collect(eps: float = 0.10):
    rows = []
    for s in SCORES:
        f = OUT / f"{s}.jsonl"
        if not f.exists():
            continue
        R = [json.loads(l) for l in f.open()]
        m = np.array([r["n_measured"] for r in R], float)
        K = np.array([r["K"] for r in R], float)
        N = np.array([r["N"] for r in R], float)
        Kn = np.array([r["K_near"] for r in R], float)
        mx = np.array([r["max_level_share"] for r in R], float)
        rows.append(dict(score=s, campaigns=len(R), N=int(N[0]), N_near=R[0]["N_near"],
                         measured=float(m.mean()), measured_sd=float(m.std()),
                         wrong=float(K.mean()), wrong_sd=float(K.std()),
                         wrong_share=float((K / N).mean()),
                         near_share_of_wrong=float(Kn.sum() / max(K.sum(), 1)),
                         wrong_near=float(Kn.mean()), wrong_far=float((K - Kn).mean()),
                         level_within_budget=float((mx <= eps).mean()),
                         max_level_share=float(mx.mean())))
        if "strata" in R[0] and s != "logistic":
            cells = [(c, v) for r in R for c, v in r["strata"].items()]
            rough = [v for c, v in cells if c.endswith("rough")]
            smooth = [v for c, v in cells if c.endswith("smooth")]
            rows[-1].update(
                N_rough=float(np.mean([r["N_rough"] for r in R])),
                rough_near_share=float(np.mean([r["rough_near"] / max(r["N_near"], 1) for r in R])),
                wrong_rough=float(np.mean([r["K_rough"] for r in R])),
                skipped_rough=float(np.mean([r["skipped_rough"] for r in R])),
                rough_cells_within_budget=float(np.mean([v["wrong"] / v["N"] <= eps for v in rough])),
                smooth_cells_within_budget=float(np.mean([v["wrong"] / v["N"] <= eps for v in smooth])),
                rough_frozen_share=float(sum(v["wrong"] for v in rough) / sum(v["N"] for v in rough)),
                levels_both_within_budget=float(np.mean([
                    all(v["wrong"] / v["N"] <= eps for c, v in r["strata"].items() if c.split("_")[0] == L)
                    for r in R for L in {c.split("_")[0] for c in r["strata"]}])))
    (OUT / "summary.json").write_text(json.dumps(rows, indent=1))
    for d in rows:
        print(json.dumps(d))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "run":
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 50
        run(n, tuple(sys.argv[3:]) or SCORES)
    elif cmd == "collect":
        collect()
