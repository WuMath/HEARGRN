"""Five-stage exploratory HEARGRN pipeline for small BEELINE networks.

The Graph of States repository motivates the explicit hypothesis/evidence graph
and state transitions. All numerical GRN estimators here are original code.
No reference network is read until after inference has produced a ranked table.
"""

from __future__ import annotations

import csv
import heapq
import json
import re
import time
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.interpolate import BSpline
from scipy.spatial.distance import squareform
from scipy.stats import rankdata, spearmanr, t as student_t


@dataclass(frozen=True)
class Config:
    seed: int = 20261006
    discovery_fraction: float = 0.6
    basis_dim: int = 4
    modules: int = 2
    screen_repeats: int = 3
    screen_fraction: float = 0.8
    lambda_ratio: float = 0.25
    lambda_module_screen: float | None = None
    lambda_gene_screen: float | None = None
    lambda_evidence: float | None = None
    tau_module: float = 1 / 3
    tau_gene: float = 1 / 3
    parent_expansion: str = "supported"
    edge_score_mode: str = "positive_gain_stability"
    edge_score_cond_weight: float = 0.0
    promoter_prior_path: str | None = None
    promoter_prior_weight: float = 1.0
    promoter_atac_dir: str | None = None
    promoter_atac_weight: float = 0.5
    promoter_rna_screen_bonus: float = 0.1
    nested_penalty_policy: str = "independent"  # Historical runs; use shared_full for nested comparisons.
    inference_folds: int = 2
    bootstraps: int = 3
    minimum_gain: float = 0.0
    minimum_stability: float = 1 / 3
    minimum_conditional: float = 0.0
    evidence_budget: float = 1e6
    complete_mandatory_evidence: bool = False
    gene_priority_bonus: float = 0.0
    screen_marginal_weight: float = 0.0
    max_gene_competitors: int | None = None
    cost_pred: float = 1.0
    cost_stab: float = 1.0
    cost_cond: float = 1.0
    fit_iterations: int = 100
    fit_tolerance: float = 1e-6
    max_real_tfs: int = 8
    max_real_targets: int = 20
    compare_static: bool = False
    calibration_fraction: float = 0.0
    calibration_alpha: float = 0.05


def read_beeline_expression(path: Path) -> tuple[list[str], list[str], np.ndarray]:
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.reader(stream)
        cell_ids = next(reader)[1:]
        genes, rows = [], []
        for row in reader:
            genes.append(row[0])
            rows.append([float(value) for value in row[1:]])
    if len(genes) != len(set(genes)) or len(cell_ids) != len(set(cell_ids)):
        raise ValueError("Duplicate gene or cell identifiers")
    x = np.asarray(rows, dtype=float).T.copy()
    if not np.isfinite(x).all():
        raise ValueError("Expression matrix contains nonfinite values")
    return genes, cell_ids, x


def split_indices(n: int, fraction: float, seed: int) -> tuple[np.ndarray, np.ndarray]:
    if not 0 < fraction < 1 or n < 10:
        raise ValueError("Need at least ten observations and a proper split fraction")
    rng = np.random.default_rng(seed)
    order = rng.permutation(n)
    cut = int(n * fraction)
    return np.sort(order[:cut]), np.sort(order[cut:])


@dataclass
class Module:
    genes: tuple[int, ...]
    mean: np.ndarray
    scale: np.ndarray
    loading: np.ndarray

    def project(self, x: np.ndarray) -> np.ndarray:
        return ((x[:, self.genes] - self.mean) / self.scale) @ self.loading


def make_modules(x_discovery: np.ndarray, targets: list[int], count: int) -> list[Module]:
    """Cluster expression profiles using D only, then fit D-only PC1."""
    target_array = np.asarray(targets, dtype=int)
    x = x_discovery[:, target_array]
    mean = x.mean(axis=0)
    std = x.std(axis=0, ddof=1)
    valid = std > 1e-10
    target_array = target_array[valid]
    if not len(target_array):
        raise ValueError("No nonconstant target gene on discovery data")
    z = (x[:, valid] - mean[valid]) / std[valid]
    if len(target_array) <= 2 or count <= 1:
        labels = np.ones(len(target_array), dtype=int)
    else:
        corr = np.corrcoef(z.T)
        distance = np.clip(1 - np.abs(corr), 0, 2)
        np.fill_diagonal(distance, 0)
        tree = linkage(squareform(distance, checks=False), method="average")
        labels = fcluster(tree, t=min(count, len(target_array)), criterion="maxclust")
    modules = []
    for label in sorted(set(labels)):
        local = np.flatnonzero(labels == label)
        genes = tuple(int(g) for g in target_array[local])
        block = z[:, local]
        _, _, vt = np.linalg.svd(block, full_matrices=False)
        loading = vt[0]
        if np.corrcoef(block @ loading, block.mean(axis=1))[0, 1] < 0:
            loading = -loading
        modules.append(Module(genes, mean[valid][local], std[valid][local], loading))
    return modules


@dataclass
class SplineBasis:
    knots: np.ndarray | None
    center: np.ndarray
    dim: int

    @classmethod
    def learn(cls, train: np.ndarray, dim: int) -> "SplineBasis":
        a, c = float(train.min()), float(train.max())
        if c <= a:
            return cls(None, np.zeros(dim), dim)
        internal = np.quantile(train, np.arange(1, dim - 2) / (dim - 2), method="inverted_cdf")
        knots = np.r_[np.repeat(a, 4), internal, np.repeat(c, 4)]
        raw = BSpline(knots, np.eye(dim + 1), 3)(np.clip(train, a, c))[:, :dim]
        return cls(knots, raw.mean(axis=0), dim)

    def transform(self, values: np.ndarray) -> np.ndarray:
        if self.knots is None:
            return np.zeros((len(values), self.dim))
        clipped = np.clip(values, self.knots[0], self.knots[-1])
        return BSpline(self.knots, np.eye(self.dim + 1), 3)(clipped)[:, : self.dim] - self.center


@dataclass
class AdditiveFit:
    tf_ids: tuple[int, ...]
    bases: tuple[SplineBasis, ...]
    theta: np.ndarray
    intercept: float
    penalty: float

    def predict(self, x: np.ndarray) -> np.ndarray:
        if not self.tf_ids:
            return np.full(len(x), self.intercept)
        blocks = [basis.transform(x[:, j]) for j, basis in zip(self.tf_ids, self.bases)]
        return self.intercept + np.column_stack(blocks) @ self.theta.ravel()

    def selected(self, tolerance: float = 1e-7) -> dict[int, bool]:
        return {j: bool(np.linalg.norm(self.theta[n]) > tolerance) for n, j in enumerate(self.tf_ids)}

    def component(self, x: np.ndarray, tf: int) -> np.ndarray:
        n = self.tf_ids.index(tf)
        return self.bases[n].transform(x[:, tf]) @ self.theta[n]


def fit_additive(x: np.ndarray, y: np.ndarray, tf_ids: list[int], cfg: Config,
                 penalty_override: float | None = None) -> AdditiveFit:
    ids = tuple(tf_ids)
    intercept = float(y.mean())
    if not ids:
        return AdditiveFit(ids, (), np.empty((0, cfg.basis_dim)), intercept,
                           float(penalty_override or 0.0))
    bases = tuple(SplineBasis.learn(x[:, j], cfg.basis_dim) for j in ids)
    design = np.column_stack([basis.transform(x[:, j]) for j, basis in zip(ids, bases)])
    yc = y - intercept
    n, p = design.shape
    if np.max(np.abs(design)) <= 1e-14:
        return AdditiveFit(ids, bases, np.zeros((len(ids), cfg.basis_dim)), intercept,
                           float(penalty_override or 0.0))
    # Lambda is a fixed ratio of the data-derived zero-solution threshold.
    gradients = (design.T @ yc / n).reshape(len(ids), cfg.basis_dim)
    penalty = (float(penalty_override) if penalty_override is not None else
               cfg.lambda_ratio * max(np.linalg.norm(g) for g in gradients))
    if not np.isfinite(penalty) or penalty < 0:
        raise ValueError("penalty must be finite and nonnegative")
    # Deterministic power iteration bounds the proximal-gradient step size.
    vector = np.ones(p) / np.sqrt(p)
    for _ in range(24):
        vector = design.T @ (design @ vector) / n
        norm = np.linalg.norm(vector)
        if norm < 1e-12:
            break
        vector /= norm
    lipschitz = max(float(np.linalg.norm(design @ vector) ** 2 / n), 1e-8)
    step = 1 / (1.05 * lipschitz)
    theta = np.zeros(p)
    momentum = theta.copy()
    accel = 1.0
    for _ in range(cfg.fit_iterations):
        gradient = design.T @ (design @ momentum - yc) / n
        candidate = (momentum - step * gradient).reshape(len(ids), cfg.basis_dim)
        lengths = np.linalg.norm(candidate, axis=1)
        candidate *= np.maximum(0, 1 - step * penalty / np.maximum(lengths, 1e-15))[:, None]
        new_theta = candidate.ravel()
        if np.linalg.norm(new_theta - theta) < cfg.fit_tolerance * (1 + np.linalg.norm(theta)):
            theta = new_theta
            break
        next_accel = (1 + np.sqrt(1 + 4 * accel * accel)) / 2
        momentum = new_theta + (accel - 1) / next_accel * (new_theta - theta)
        theta, accel = new_theta, next_accel
    return AdditiveFit(ids, bases, theta.reshape(len(ids), cfg.basis_dim), intercept, penalty)


def screen_frequency(x: np.ndarray, y: np.ndarray, ids: list[int], cfg: Config, seed: int) -> dict[int, float]:
    counts = {j: 0 for j in ids}
    if not ids:
        return counts
    rng = np.random.default_rng(seed)
    size = max(8, int(len(y) * cfg.screen_fraction))
    for _ in range(cfg.screen_repeats):
        sub = rng.choice(len(y), size=size, replace=False)
        fit = fit_additive(x[sub], y[sub], ids, cfg)
        for j, flag in fit.selected().items():
            counts[j] += int(flag)
    return {j: value / cfg.screen_repeats for j, value in counts.items()}


def residual_association(xtr: np.ndarray, ytr: np.ndarray, xte: np.ndarray, yte: np.ndarray,
                         tf: int, competitors: list[int]) -> float:
    others = [j for j in competitors if j != tf]
    train = np.column_stack([np.ones(len(xtr)), xtr[:, others]])
    test = np.column_stack([np.ones(len(xte)), xte[:, others]])
    coef_x = np.linalg.lstsq(train, xtr[:, tf], rcond=None)[0]
    coef_y = np.linalg.lstsq(train, ytr, rcond=None)[0]
    rx = xte[:, tf] - test @ coef_x
    ry = yte - test @ coef_y
    if rx.std() < 1e-12 or ry.std() < 1e-12:
        return 0.0
    rho = spearmanr(rx, ry).statistic
    return 0.0 if np.isnan(rho) else abs(float(rho))


def evidence_for_response(x: np.ndarray, y: np.ndarray, competitors: list[int], cfg: Config,
                          seed: int) -> dict[int, dict[str, float]]:
    """I-only fold evidence; every spline is learned from its own training fold."""
    if not competitors:
        return {}
    rng = np.random.default_rng(seed)
    fold_ids = np.array_split(rng.permutation(len(y)), cfg.inference_folds)
    records = {j: {"gains": [], "conditions": [], "stabilities": [], "slopes": []} for j in competitors}
    for fold, test in enumerate(fold_ids):
        train = np.setdiff1d(np.arange(len(y)), test, assume_unique=True)
        full = fit_additive(x[train], y[train], competitors, cfg)
        mse_full = np.mean((y[test] - full.predict(x[test])) ** 2)
        selected_counts = {j: 0 for j in competitors}
        for _ in range(cfg.bootstraps):
            boot = rng.choice(train, size=len(train), replace=True)
            selected = fit_additive(x[boot], y[boot], competitors, cfg).selected()
            for j in competitors:
                selected_counts[j] += int(selected[j])
        for j in competitors:
            reduced = fit_additive(x[train], y[train], [k for k in competitors if k != j],
                                   cfg, penalty_override=(full.penalty if
                                   cfg.nested_penalty_policy == "shared_full" else None))
            mse_reduced = np.mean((y[test] - reduced.predict(x[test])) ** 2)
            records[j]["gains"].append(float((mse_reduced - mse_full) / (mse_reduced + 1e-10)))
            records[j]["conditions"].append(residual_association(x[train], y[train], x[test], y[test], j, competitors))
            records[j]["stabilities"].append(selected_counts[j] / cfg.bootstraps)
            scale = max(float(np.std(x[test, j])), 1e-8) * 1e-3
            plus, minus = x[test].copy(), x[test].copy()
            plus[:, j] += scale
            minus[:, j] -= scale
            slope = (full.component(plus, j) - full.component(minus, j)) / (2 * scale)
            records[j]["slopes"].append(float(np.mean(slope)))
    return {j: {
        "pred": float(np.median(record["gains"])),
        "cond": float(np.median(record["conditions"])),
        "stab": float(np.mean(record["stabilities"])),
        "slope": float(np.median(record["slopes"])),
        "fold_gains": record["gains"],
        "fold_conditions": record["conditions"],
        "fold_stabilities": record["stabilities"],
        "fold_slopes": record["slopes"],
    } for j, record in records.items()}


class LazyEvidence:
    """Compute a requested RNA statistic only when the scheduler asks for it.

    Shared full and bootstrap fits are cached within a response. `cpu_seconds`
    measures actual process CPU used by evidence queries, not configured cost.
    """

    def __init__(self, x: np.ndarray, y: np.ndarray, competitors: list[int],
                 cfg: Config, seed: int):
        self.x, self.y, self.competitors, self.cfg, self.seed = x, y, competitors, cfg, seed
        rng = np.random.default_rng(seed)
        self.tests = np.array_split(rng.permutation(len(y)), cfg.inference_folds)
        self.trains = [np.setdiff1d(np.arange(len(y)), test, assume_unique=True)
                       for test in self.tests]
        self.full: dict[int, AdditiveFit] = {}
        self.boot: dict[int, dict[int, float]] = {}
        self.values: dict[int, dict] = {j: {} for j in competitors}
        self.cpu_seconds = 0.0
        self.fit_count = 0
        self.query_count = 0

    def _fit(self, x: np.ndarray, y: np.ndarray, ids: list[int],
             penalty_override: float | None = None) -> AdditiveFit:
        self.fit_count += 1
        return fit_additive(x, y, ids, self.cfg, penalty_override=penalty_override)

    def _full(self, fold: int) -> AdditiveFit:
        if fold not in self.full:
            train = self.trains[fold]
            self.full[fold] = self._fit(self.x[train], self.y[train], self.competitors)
        return self.full[fold]

    def query(self, tf: int, kind: str) -> float:
        if tf not in self.values:
            raise KeyError(tf)
        if kind in self.values[tf]:
            return self.values[tf][kind]
        start = time.process_time()
        try:
            if kind == "pred":
                gains, slopes = [], []
                for fold, (train, test) in enumerate(zip(self.trains, self.tests)):
                    full = self._full(fold)
                    reduced = self._fit(self.x[train], self.y[train],
                                        [k for k in self.competitors if k != tf],
                                        penalty_override=(full.penalty if
                                        self.cfg.nested_penalty_policy == "shared_full" else None))
                    mse_full = np.mean((self.y[test] - full.predict(self.x[test])) ** 2)
                    mse_reduced = np.mean((self.y[test] - reduced.predict(self.x[test])) ** 2)
                    gains.append(float((mse_reduced - mse_full) / (mse_reduced + 1e-10)))
                    scale = max(float(np.std(self.x[test, tf])), 1e-8) * 1e-3
                    plus, minus = self.x[test].copy(), self.x[test].copy()
                    plus[:, tf] += scale
                    minus[:, tf] -= scale
                    slopes.append(float(np.mean((full.component(plus, tf) -
                                                  full.component(minus, tf)) / (2 * scale))))
                self.values[tf].update(pred=float(np.median(gains)), slope=float(np.median(slopes)),
                                       fold_gains=gains, fold_slopes=slopes)
            elif kind == "cond":
                values = [residual_association(self.x[train], self.y[train],
                                               self.x[test], self.y[test], tf,
                                               self.competitors)
                          for train, test in zip(self.trains, self.tests)]
                self.values[tf].update(cond=float(np.median(values)), fold_conditions=values)
            elif kind == "stab":
                values = []
                for fold, train in enumerate(self.trains):
                    if fold not in self.boot:
                        rng = np.random.default_rng(self.seed + 100_003 * (fold + 1))
                        counts = {j: 0 for j in self.competitors}
                        for _ in range(self.cfg.bootstraps):
                            sample = rng.choice(train, size=len(train), replace=True)
                            selected = self._fit(self.x[sample], self.y[sample],
                                                 self.competitors).selected()
                            for j in self.competitors:
                                counts[j] += int(selected[j])
                        self.boot[fold] = {j: counts[j] / self.cfg.bootstraps
                                           for j in self.competitors}
                    values.append(self.boot[fold][tf])
                self.values[tf].update(stab=float(np.mean(values)), fold_stabilities=values)
            else:
                raise ValueError(f"unknown evidence kind: {kind}")
            self.query_count += 1
            return self.values[tf][kind]
        finally:
            self.cpu_seconds += time.process_time() - start


@dataclass
class Hypothesis:
    identifier: str
    layer: str
    regulator: int
    target: int
    parents: set[str] = field(default_factory=set)
    state: str = "Candidate"
    acquired: dict[str, float] = field(default_factory=dict)
    evidence: dict[str, float] = field(default_factory=dict)
    belief: float = 0.0
    importance: float = 0.0


@dataclass(frozen=True)
class _PriorityEntry:
    priority: float
    identifier: str
    kind: str
    version: int

    def __lt__(self, other: "_PriorityEntry") -> bool:
        # heapq is a min-heap; reverse the original max(tuple) order exactly.
        return (self.priority, self.identifier, self.kind) > (
            other.priority, other.identifier, other.kind)


class BeliefGraph:
    """GoS-inspired explicit parent links, provenance, and reversible states."""

    def __init__(self, cfg: Config):
        self.cfg = cfg
        self.nodes: dict[str, Hypothesis] = {}
        self.events: list[dict] = []
        self.cost = 0.0
        # Full screened expansion would rescan every candidate for every
        # evidence query. A lazy heap preserves the original priority rule.
        self._heap: list[_PriorityEntry] | None = (
            [] if cfg.parent_expansion == "screened" and cfg.max_real_targets > 100 else None)
        self._versions: dict[str, int] = {}

    def _push_priorities(self, node: Hypothesis) -> None:
        if self._heap is None:
            return
        version = self._versions[node.identifier]
        for kind in ("pred", "stab", "cond"):
            if kind in node.acquired:
                continue
            cost = getattr(self.cfg, f"cost_{kind}")
            mandatory = kind in ("pred", "stab") and not {"pred", "stab"}.issubset(node.acquired)
            uncertainty = (1.0 if mandatory else
                           4 * np.exp(-node.belief) / (1 + np.exp(-node.belief)) ** 2)
            priority = (0.1 + node.importance) * uncertainty / cost
            if node.layer == "gene":
                priority += self.cfg.gene_priority_bonus
            if (self.cfg.complete_mandatory_evidence and kind in ("pred", "stab") and
                    len({"pred", "stab"} & node.acquired.keys()) == 1):
                priority += 10.0
            heapq.heappush(self._heap, _PriorityEntry(float(priority), node.identifier, kind, version))

    def add(self, node: Hypothesis) -> None:
        if node.identifier in self.nodes:
            self.nodes[node.identifier].parents |= node.parents
        else:
            self.nodes[node.identifier] = node
            self.events.append({"event": "candidate", "hypothesis": node.identifier})
            if self._heap is not None:
                self._versions[node.identifier] = 0
                self._push_priorities(node)

    def acquire(self, identifier: str, kind: str, value: float) -> None:
        node = self.nodes[identifier]
        cost = getattr(self.cfg, f"cost_{kind}")
        if kind in node.acquired:
            return
        if self.cost + cost > self.cfg.evidence_budget:
            return
        node.acquired[kind] = value
        self.cost += cost
        # These are search indices, not calibrated Z scores or posterior odds.
        node.belief = sum(max(0.0, node.acquired.get(q, 0.0)) for q in ("pred", "cond", "stab"))
        self.events.append({"event": "evidence", "hypothesis": identifier,
                            "kind": kind, "value": value, "source": "inference_RNA", "cost_total": self.cost})
        self.update_state(identifier)
        if self._heap is not None:
            self._versions[identifier] += 1
            self._push_priorities(node)

    def update_state(self, identifier: str) -> None:
        node = self.nodes[identifier]
        old = node.state
        if "pred" in node.acquired and "stab" in node.acquired:
            passes = node.acquired["pred"] > self.cfg.minimum_gain and node.acquired["stab"] >= self.cfg.minimum_stability
            if "cond" in node.acquired:
                passes &= node.acquired["cond"] > self.cfg.minimum_conditional
            node.state = "Supported" if passes else "Uncertain"
        if old != node.state:
            self.events.append({"event": "transition", "hypothesis": identifier,
                                "from": old, "to": node.state})
        if old == "Supported" and node.state != "Supported" and node.layer == "module":
            self._backtrack_parent(identifier)

    def _backtrack_parent(self, parent: str) -> None:
        if self.cfg.parent_expansion == "screened":
            return
        for node in self.nodes.values():
            if parent in node.parents and node.state == "Supported":
                if not any(self.nodes[p].state == "Supported" for p in node.parents):
                    node.state = "Uncertain"
                    self.events.append({"event": "backtrack", "hypothesis": node.identifier,
                                        "reason": "no_supported_parent"})

    def next_pair(self) -> tuple[str, str] | None:
        if self._heap is not None:
            while self._heap:
                top = self._heap[0]
                node = self.nodes[top.identifier]
                if top.version != self._versions[top.identifier] or top.kind in node.acquired:
                    heapq.heappop(self._heap)
                    continue
                if self.cost + getattr(self.cfg, f"cost_{top.kind}") > self.cfg.evidence_budget:
                    heapq.heappop(self._heap)
                    continue
                return top.identifier, top.kind
            return None
        choices = []
        for key, node in self.nodes.items():
            if (self.cfg.parent_expansion == "supported" and node.layer == "gene" and
                    not any(self.nodes[p].state == "Supported" for p in node.parents)):
                continue
            for kind in ("pred", "stab", "cond"):
                if kind in node.acquired:
                    continue
                cost = getattr(self.cfg, f"cost_{kind}")
                if self.cost + cost > self.cfg.evidence_budget:
                    continue
                mandatory = kind in ("pred", "stab") and not {"pred", "stab"}.issubset(node.acquired)
                uncertainty = 1.0 if mandatory else 4 * np.exp(-node.belief) / (1 + np.exp(-node.belief)) ** 2
                priority = (0.1 + node.importance) * uncertainty / cost
                if node.layer == "gene":
                    priority += self.cfg.gene_priority_bonus
                if (self.cfg.complete_mandatory_evidence and kind in ("pred", "stab") and
                        len({"pred", "stab"} & node.acquired.keys()) == 1):
                    priority += 10.0
                choices.append((priority, key, kind))
        if not choices:
            return None
        _, key, kind = max(choices, key=lambda v: (v[0], v[1], v[2]))
        return key, kind


def read_reference(path: Path, genes: list[str]) -> set[tuple[str, str]]:
    space = set(genes)
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = csv.DictReader(stream)
        return {(r["Gene1"], r["Gene2"]) for r in rows
                if r["Gene1"] in space and r["Gene2"] in space and r["Gene1"] != r["Gene2"]}


def jaspar_tf_names(path: Path) -> set[str]:
    """Exact-name TFs from MEME motif headers; independent of BEELINE truth."""
    text = path.read_text(encoding="utf-8")
    return {name.upper() for name in re.findall(r"(?m)^MOTIF [^ ]+ ([^\r\n]+)", text)}


def average_precision(labels: np.ndarray, scores: np.ndarray) -> float:
    if labels.sum() == 0:
        return float("nan")
    order = np.argsort(-scores, kind="stable")
    ranked = labels[order]
    ordered_scores = scores[order]
    boundaries = np.r_[np.flatnonzero(np.diff(ordered_scores) != 0), len(ranked) - 1]
    true_cum = np.cumsum(ranked)
    previous = np.r_[0, true_cum[boundaries[:-1]]]
    positives_per_tie = true_cum[boundaries] - previous
    precision_at_tie = true_cum[boundaries] / (boundaries + 1)
    return float((positives_per_tie * precision_at_tie).sum() / ranked.sum())


def rank_candidate_prediction_gains(rows: list[dict], cond_weight: float = 0.0) -> None:
    """Write relative ranks for candidate predictive gain and optional association.

    Signed gains determine order, including negative gains. The resulting
    percentile is a ranking index, not evidence of a positive effect.
    """
    for row in rows:
        row["score"] = 0.0
    for field, weight in (("pred_gain", 1 - cond_weight), ("cond_assoc", cond_weight)):
        if weight == 0:
            continue
        selected = [i for i, row in enumerate(rows)
                    if row["candidate"] and row[field] is not None and
                    np.isfinite(row[field])]
        if selected:
            values = [rows[i][field] for i in selected]
            percentile = rankdata(values, method="average") / len(selected)
            for i, value in zip(selected, percentile):
                rows[i]["score"] += float(weight * value)


def by_adjust(pvalues: np.ndarray) -> np.ndarray:
    """Benjamini–Yekutieli adjustment for a fixed family under dependence."""
    pvalues = np.asarray(pvalues, dtype=float)
    m = len(pvalues)
    if m == 0:
        return pvalues.copy()
    if np.any(~np.isfinite(pvalues)) or np.any((pvalues < 0) | (pvalues > 1)):
        raise ValueError("p-values must be finite in [0,1]")
    order = np.argsort(pvalues)
    harmonic = np.sum(1 / np.arange(1, m + 1))
    ranked = np.minimum(1.0, pvalues[order] * m * harmonic / np.arange(1, m + 1))
    adjusted = np.empty(m)
    adjusted[order] = np.minimum.accumulate(ranked[::-1])[::-1]
    return adjusted


def heldout_loss_test(differences: np.ndarray) -> tuple[float, float, float]:
    """One-sided test of mean(reduced loss - full loss) > 0 on untouched units.

    Student t calibration requires independent test units; it is approximate
    for skewed loss differences and invalid for clustered cells treated as iid.
    """
    values = np.asarray(differences, dtype=float)
    n = len(values)
    if n < 20 or not np.isfinite(values).all():
        raise ValueError("at least 20 finite independent calibration units required")
    mean = float(values.mean())
    se = float(values.std(ddof=1) / np.sqrt(n))
    if se <= 1e-12:
        return mean, 0.0, 1.0
    statistic = mean / se
    return mean, statistic, float(student_t.sf(statistic, df=n - 1))


def run_dataset(folder: Path, output: Path, cfg: Config,
                tf_names: set[str] | None = None) -> dict:
    folder, output = Path(folder), Path(output)
    if cfg.parent_expansion not in {"supported", "screened"}:
        raise ValueError("parent_expansion must be supported or screened")
    if not np.isfinite(cfg.gene_priority_bonus) or cfg.gene_priority_bonus < 0:
        raise ValueError("gene_priority_bonus must be finite and nonnegative")
    if not np.isfinite(cfg.screen_marginal_weight) or cfg.screen_marginal_weight < 0:
        raise ValueError("screen_marginal_weight must be finite and nonnegative")
    if cfg.max_gene_competitors is not None and cfg.max_gene_competitors < 1:
        raise ValueError("max_gene_competitors must be positive")
    if cfg.edge_score_mode not in {"positive_gain_stability", "gain_rank"}:
        raise ValueError("edge_score_mode must be positive_gain_stability or gain_rank")
    if not 0 <= cfg.edge_score_cond_weight <= 1:
        raise ValueError("edge_score_cond_weight must be in [0,1]")
    if not np.isfinite(cfg.promoter_prior_weight) or cfg.promoter_prior_weight < 0:
        raise ValueError("promoter prior weight must be finite and nonnegative")
    if any(not np.isfinite(value) or value < 0 for value in
           (cfg.promoter_atac_weight, cfg.promoter_rna_screen_bonus)):
        raise ValueError("promoter ATAC weights must be finite and nonnegative")
    if cfg.promoter_atac_dir is not None and cfg.promoter_prior_path is None:
        raise ValueError("promoter ATAC rescue requires a promoter motif prior")
    if cfg.nested_penalty_policy not in {"independent", "shared_full"}:
        raise ValueError("nested_penalty_policy must be independent or shared_full")
    costs = (cfg.cost_pred, cfg.cost_stab, cfg.cost_cond)
    if any(not np.isfinite(value) or value <= 0 for value in costs):
        raise ValueError("evidence query costs must be finite and positive")
    penalties = (cfg.lambda_ratio, cfg.lambda_module_screen,
                 cfg.lambda_gene_screen, cfg.lambda_evidence)
    if any(value is not None and (not np.isfinite(value) or value < 0)
           for value in penalties):
        raise ValueError("penalty ratios must be finite and nonnegative")
    module_cfg = replace(cfg, lambda_ratio=(cfg.lambda_module_screen
                                            if cfg.lambda_module_screen is not None
                                            else cfg.lambda_ratio))
    gene_cfg = replace(cfg, lambda_ratio=(cfg.lambda_gene_screen
                                          if cfg.lambda_gene_screen is not None
                                          else cfg.lambda_ratio))
    evidence_cfg = replace(cfg, lambda_ratio=(cfg.lambda_evidence
                                              if cfg.lambda_evidence is not None
                                              else cfg.lambda_ratio))
    genes, cells, x = read_beeline_expression(folder / "ExpressionData.csv")
    n, p = x.shape
    discovery, inference = split_indices(n, cfg.discovery_fraction, cfg.seed)
    if not 0 <= cfg.calibration_fraction < 0.5:
        raise ValueError("calibration_fraction must be in [0, 0.5)")
    if cfg.calibration_fraction:
        evidence_local, calibration_local = split_indices(
            len(inference), 1 - cfg.calibration_fraction, cfg.seed + 97531)
        evidence_indices = inference[evidence_local]
        calibration_indices = inference[calibration_local]
        if len(calibration_indices) < 20:
            raise ValueError("calibration needs at least 20 held-out independent units")
    else:
        evidence_indices = inference
        calibration_indices = np.empty(0, dtype=int)
    selection = {"mode": "all_input_genes"}
    if p > 40:
        if tf_names is None:
            raise ValueError("Large real dataset requires an independent TF annotation")
        tf_pool = [j for j, gene in enumerate(genes) if gene.upper() in tf_names]
        target_pool = [j for j, gene in enumerate(genes)
                       if gene.upper() not in tf_names and not gene.upper().startswith("ERCC-")]
        if not tf_pool or not target_pool:
            raise ValueError("No annotated TFs or non-TF targets in real expression")
        variance = x[discovery].var(axis=0, ddof=1)
        tf_selected = sorted(tf_pool, key=lambda j: (-variance[j], genes[j]))[: cfg.max_real_tfs]
        target_selected = sorted(target_pool, key=lambda j: (-variance[j], genes[j]))[: cfg.max_real_targets]
        chosen = sorted(tf_selected + target_selected)
        selection = {"mode": "D_only_variance_excluding_ERCC", "original_genes": p,
                     "selected_tfs": [genes[j] for j in tf_selected],
                     "selected_targets": [genes[j] for j in target_selected]}
        x = x[:, chosen]
        genes = [genes[j] for j in chosen]
        p = len(genes)
    if tf_names is None:
        # Diagnostic fallback only: no independent regulator annotations.
        regulators = list(range(p))
        targets = list(range(p))
        tf_policy = "all_expressed_genes_diagnostic"
    else:
        regulators = [j for j, gene in enumerate(genes) if gene.upper() in tf_names]
        targets = [j for j in range(p) if j not in regulators]
        tf_policy = "external_exact_name_TF_annotation"
    if not regulators or not targets:
        raise ValueError("Regulator or non-TF target set is empty")
    screening_start = time.process_time()
    modules = make_modules(x[discovery], targets, cfg.modules)
    module_outputs = np.column_stack([module.project(x) for module in modules])
    module_freq = {}
    module_competitors = {}
    for r, module in enumerate(modules):
        module_competitors[r] = [k for k in regulators if k not in module.genes]
        module_freq[r] = screen_frequency(x[discovery], module_outputs[discovery, r], module_competitors[r],
                                          module_cfg, cfg.seed + 31 * (r + 1))
    # When no external TF list exists, a TF can occur in the response module.
    # Such a parent would use its own expression to predict itself; exclude it.
    parent_candidates = {(k, r) for r, frequencies in module_freq.items()
                         for k, value in frequencies.items()
                         if value >= cfg.tau_module and k not in modules[r].genes}
    marginal = None
    if cfg.screen_marginal_weight or cfg.max_gene_competitors is not None:
        x_disc = x[discovery]
        tf_block = x_disc[:, regulators] - x_disc[:, regulators].mean(axis=0)
        target_block = x_disc[:, targets] - x_disc[:, targets].mean(axis=0)
        tf_norm = np.linalg.norm(tf_block, axis=0)
        target_norm = np.linalg.norm(target_block, axis=0)
        denom = np.maximum(tf_norm[:, None] * target_norm[None, :], 1e-12)
        marginal = np.abs(tf_block.T @ target_block / denom).astype(np.float32)
        tf_offset = {k: j for j, k in enumerate(regulators)}
        target_offset = {g: j for j, g in enumerate(targets)}
    gene_competitors = {}
    gene_freq = {}
    for g in targets:
        parents = [r for r, module in enumerate(modules) if g in module.genes]
        competitors = sorted({k for r in parents for k, value in module_freq[r].items()
                              if value >= cfg.tau_module and k not in modules[r].genes and k != g})
        if cfg.max_gene_competitors is not None and len(competitors) > cfg.max_gene_competitors:
            competitors = sorted(competitors,
                                 key=lambda k: (-float(marginal[tf_offset[k], target_offset[g]]),
                                                genes[k]))[:cfg.max_gene_competitors]
        gene_competitors[g] = competitors
        gene_freq[g] = screen_frequency(x[discovery], x[discovery, g], competitors,
                                        gene_cfg, cfg.seed + 101 * (g + 1))
    screening_cpu_seconds = time.process_time() - screening_start
    graph = BeliefGraph(cfg)
    for k, r in sorted(parent_candidates):
        ident = f"module:{genes[k]}:{r}"
        graph.add(Hypothesis(ident, "module", k, r, importance=module_freq[r][k]))
    if cfg.parent_expansion == "screened":
        for g in targets:
            for k in gene_competitors[g]:
                if gene_freq[g].get(k, 0.0) < cfg.tau_gene:
                    continue
                parents = {f"module:{genes[k]}:{r}" for r, module in enumerate(modules)
                           if g in module.genes and (k, r) in parent_candidates}
                if parents:
                    graph.add(Hypothesis(f"gene:{genes[k]}:{genes[g]}", "gene", k, g,
                                         parents=parents,
                                         importance=(gene_freq[g][k] +
                                                     cfg.screen_marginal_weight *
                                                     float(marginal[tf_offset[k], target_offset[g]])
                                                     if marginal is not None else gene_freq[g][k])))
    # Every response uses the same predictor matrix. Materialize it once: the
    # advanced-indexing expression otherwise allocates one full copy per gene.
    x_evidence = x[evidence_indices]
    module_evidence = {r: LazyEvidence(x_evidence, module_outputs[evidence_indices, r], module_competitors[r],
                                       evidence_cfg, cfg.seed + 1001 * (r + 1))
                       for r in range(len(modules))}
    gene_evidence = {g: LazyEvidence(x_evidence, x_evidence[:, g], gene_competitors[g],
                                     evidence_cfg, cfg.seed + 2003 * (g + 1))
                     for g in targets}
    while True:
        choice = graph.next_pair()
        if choice is None:
            break
        key, kind = choice
        node = graph.nodes[key]
        engine = module_evidence[node.target] if node.layer == "module" else gene_evidence[node.target]
        graph.acquire(key, kind, engine.query(node.regulator, kind))
        if cfg.parent_expansion == "supported" and node.layer == "module" and node.state == "Supported":
            for g in modules[node.target].genes:
                if g == node.regulator or gene_freq[g].get(node.regulator, 0.0) < cfg.tau_gene:
                    continue
                child = f"gene:{genes[node.regulator]}:{genes[g]}"
                graph.add(Hypothesis(child, "gene", node.regulator, g,
                                     parents={key},
                                     importance=(gene_freq[g][node.regulator] +
                                                 cfg.screen_marginal_weight *
                                                 float(marginal[tf_offset[node.regulator], target_offset[g]])
                                                 if marginal is not None else gene_freq[g][node.regulator])))
    for node in graph.nodes.values():
        if node.state == "Candidate":
            node.state = "Uncertain"
    ranked = []
    for k in regulators:
        for g in targets:
            if k == g:
                continue
            key = f"gene:{genes[k]}:{genes[g]}"
            node = graph.nodes.get(key)
            evidence = gene_evidence[g].values.get(k)
            score = (max(0.0, evidence.get("pred", 0.0)) * evidence.get("stab", 0.0)
                     if evidence is not None and node is not None else 0.0)
            ranked.append({"regulator": genes[k], "target": genes[g], "score": float(score),
                           "candidate": int(node is not None),
                           "state": node.state if node else "NotProposed",
                           **({"discovery_abs_corr": float(marginal[tf_offset[k], target_offset[g]])}
                              if marginal is not None else {}),
                           "pred_gain": evidence.get("pred") if evidence else None,
                           "cond_assoc": evidence.get("cond") if evidence else None,
                           "stability": evidence.get("stab") if evidence else None,
                           "slope": evidence.get("slope") if evidence else None})
    if cfg.edge_score_mode == "gain_rank":
        rank_candidate_prediction_gains(ranked, cfg.edge_score_cond_weight)
    if cfg.promoter_prior_path is not None:
        import pandas as pd
        if cfg.promoter_atac_dir is None:
            from .promoter_prior import apply_promoter_prior
            transformed = apply_promoter_prior(
                pd.DataFrame(ranked), Path(cfg.promoter_prior_path),
                cfg.promoter_prior_weight)
        else:
            from .multiome_rescue import apply_multiome_rescue
            transformed = apply_multiome_rescue(
                pd.DataFrame(ranked), Path(cfg.promoter_prior_path),
                Path(cfg.promoter_atac_dir), discovery, cells,
                cfg.promoter_prior_weight, cfg.promoter_atac_weight,
                cfg.promoter_rna_screen_bonus)
        ranked = transformed.to_dict("records")
    active_engines = list(module_evidence.values()) + list(gene_evidence.values())
    measured = {"cpu_seconds": sum(e.cpu_seconds for e in active_engines),
                "fit_count": sum(e.fit_count for e in active_engines),
                "query_count": sum(e.query_count for e in active_engines)}
    screened_pairs = {(k, g) for g in targets for k in gene_competitors[g]
                      if gene_freq[g].get(k, 0.0) >= cfg.tau_gene and
                      any((k, r) in parent_candidates for r, module in enumerate(modules)
                          if g in module.genes)}
    static_result = None
    if cfg.compare_static:
        # Both strategies share D-only screening and the same fixed candidate
        # universe; the static strategy queries all three RNA evidence types.
        static_modules = {r: LazyEvidence(x_evidence, module_outputs[evidence_indices, r], module_competitors[r],
                                          evidence_cfg, cfg.seed + 1001 * (r + 1))
                          for r in range(len(modules))}
        static_genes = {g: LazyEvidence(x_evidence, x_evidence[:, g], gene_competitors[g],
                                        evidence_cfg, cfg.seed + 2003 * (g + 1)) for g in targets}
        for k, r in sorted(parent_candidates):
            for kind in ("pred", "stab", "cond"):
                static_modules[r].query(k, kind)
        for k, g in sorted(screened_pairs):
            for kind in ("pred", "stab", "cond"):
                static_genes[g].query(k, kind)
        all_static = list(static_modules.values()) + list(static_genes.values())
        static_scores = np.asarray([
            max(0.0, static_genes[g].values[k]["pred"]) * static_genes[g].values[k]["stab"]
            if (k, g) in screened_pairs else 0.0
            for k in regulators for g in targets if k != g])
        static_result = {
            "cpu_seconds": sum(e.cpu_seconds for e in all_static),
            "fit_count": sum(e.fit_count for e in all_static),
            "query_count": sum(e.query_count for e in all_static),
            "screened_gene_pairs": len(screened_pairs),
            "scores": static_scores,
        }
        static_result["total_screen_plus_evidence_cpu_seconds"] = (
            screening_cpu_seconds + static_result["cpu_seconds"])
    calibration_rows = []
    calibration_cpu = 0.0
    calibration_fits = 0
    if len(calibration_indices):
        start = time.process_time()
        full_cache: dict[int, AdditiveFit] = {}
        for k, g in sorted(screened_pairs):
            competitors = gene_competitors[g]
            if g not in full_cache:
                full_cache[g] = fit_additive(x[evidence_indices], x[evidence_indices, g],
                                             competitors, evidence_cfg)
                calibration_fits += 1
            reduced = fit_additive(x[evidence_indices], x[evidence_indices, g],
                                   [j for j in competitors if j != k], evidence_cfg,
                                   penalty_override=(full_cache[g].penalty if
                                   cfg.nested_penalty_policy == "shared_full" else None))
            calibration_fits += 1
            y_test = x[calibration_indices, g]
            full_loss = (y_test - full_cache[g].predict(x[calibration_indices])) ** 2
            reduced_loss = (y_test - reduced.predict(x[calibration_indices])) ** 2
            mean, statistic, pvalue = heldout_loss_test(reduced_loss - full_loss)
            calibration_rows.append({"regulator": genes[k], "target": genes[g],
                                     "mean_loss_difference": mean, "t_statistic": statistic,
                                     "p_value": pvalue})
        calibration_cpu = time.process_time() - start
        adjusted = by_adjust(np.asarray([row["p_value"] for row in calibration_rows]))
        for row, q in zip(calibration_rows, adjusted):
            row["q_by"] = float(q)
            row["predictive_discovery"] = int(row["mean_loss_difference"] > 0 and
                                              q <= cfg.calibration_alpha)
        calibrated = {(row["regulator"], row["target"]): row for row in calibration_rows}
        for row in ranked:
            item = calibrated.get((row["regulator"], row["target"]))
            row["predictive_q_by"] = item["q_by"] if item else None
            row["predictive_discovery"] = item["predictive_discovery"] if item else 0
    # Evaluation starts here; no method above receives the reference network.
    eval_space = {(genes[k], genes[g]) for k in regulators for g in targets if k != g}
    reference_path = folder / "refNetwork.csv"
    truth = read_reference(reference_path, genes) & eval_space if reference_path.exists() else None
    if truth is not None:
        for row in ranked:
            row["reference_edge"] = int((row["regulator"], row["target"]) in truth)
    labels = np.array([row["reference_edge"] for row in ranked]) if truth is not None else None
    scores = np.array([row["score"] for row in ranked])
    candidate_labels = np.array([row["candidate"] for row in ranked])
    supported = np.array([row["state"] == "Supported" for row in ranked])
    summary = {
        "dataset": folder.name,
        "status": (("exploratory_multimodal_pilot" if truth is not None
                    else "unvalidated_real_multimodal_case")
                   if cfg.promoter_prior_path is not None else
                   ("exploratory_RNA_only_pilot" if truth is not None
                    else "unvalidated_real_RNA_only_case")),
        "score_input": ("RNA_gain_plus_motif_and_discovery_ATAC"
                        if cfg.promoter_atac_dir is not None else
                        "RNA_gain_plus_promoter_motif"
                        if cfg.promoter_prior_path is not None else "RNA_only"),
        "cells": n, "genes": p, "candidate_regulators": len(regulators),
        "target_genes": len(targets), "evaluation_pairs": len(eval_space),
        "discovery_cells": len(discovery), "inference_cells": len(inference),
        "evidence_cells": len(evidence_indices), "calibration_cells": len(calibration_indices),
        "modules": len(modules), "reference_nonself_edges": len(truth) if truth is not None else None,
        "candidate_edges": int(candidate_labels.sum()),
        "candidate_recall": float((labels * candidate_labels).sum() / labels.sum()) if labels is not None and labels.sum() else None,
        "supported_edges": int(supported.sum()),
        "supported_precision": float(labels[supported].mean()) if labels is not None and supported.any() else None,
        "supported_recall": float((labels * supported).sum() / labels.sum()) if labels is not None and labels.sum() else None,
        "average_precision": average_precision(labels, scores) if labels is not None else None,
        "prevalence": float(labels.mean()) if labels is not None else None,
        "evidence_cost": graph.cost, "events": len(graph.events),
        "measured_active_evidence": measured,
        "screening_cpu_seconds": screening_cpu_seconds,
        "active_screen_plus_evidence_cpu_seconds": (
            screening_cpu_seconds + measured["cpu_seconds"]),
        "predictive_calibration": {
            "tested_pairs": len(calibration_rows),
            "by_discoveries": sum(row["predictive_discovery"] for row in calibration_rows),
            "alpha": cfg.calibration_alpha,
            "cpu_seconds": calibration_cpu, "fit_count": calibration_fits,
            "null": "conditional mean held-out loss improvement <= 0; not a causal GRN null",
            "assumption": "independent calibration units and approximately calibrated one-sided t p-values",
            "status": "assumption_limited" if calibration_rows else "not_run",
        },
        "calibration_status": ("heldout_predictive_BY_assumption_limited; graph_states_exploratory"
                               if calibration_rows else "uncalibrated_exploratory"),
        "cost_semantics": "configured_logical_cost plus measured on-demand RNA evidence CPU and fit counts; screening excluded",
        "tf_policy": tf_policy,
        "gene_selection": selection,
        "module_policy": ("non_TF_targets_only" if tf_names is not None else
                          "all_targets_diagnostic; exclude regulator genes within each response module"),
        "config": asdict(cfg),
    }
    if static_result is not None:
        summary["static_all_screened_evidence"] = {
            k: value for k, value in static_result.items() if k != "scores"}
        summary["static_all_screened_evidence"]["average_precision"] = (
            average_precision(labels, static_result["scores"]) if labels is not None else None)
        summary["static_all_screened_evidence"]["active_cpu_ratio"] = (
            measured["cpu_seconds"] / static_result["cpu_seconds"]
            if static_result["cpu_seconds"] else None)
        summary["static_all_screened_evidence"]["active_total_cpu_ratio"] = (
            (screening_cpu_seconds + measured["cpu_seconds"]) /
            static_result["total_screen_plus_evidence_cpu_seconds"]
            if static_result["total_screen_plus_evidence_cpu_seconds"] else None)
    output.mkdir(parents=True, exist_ok=True)
    with (output / "predicted_edges.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(ranked[0]))
        writer.writeheader()
        writer.writerows(ranked)
    if calibration_rows:
        with (output / "predictive_calibration.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(calibration_rows[0]))
            writer.writeheader()
            writer.writerows(calibration_rows)
    (output / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (output / "state_events.json").write_text(json.dumps(graph.events, indent=2), encoding="utf-8")
    (output / "modules.json").write_text(json.dumps([
        {"id": r, "genes": [genes[g] for g in module.genes],
         "loading": module.loading.tolist(), "mean": module.mean.tolist(), "scale": module.scale.tolist()}
        for r, module in enumerate(modules)], indent=2), encoding="utf-8")
    (output / "screening.json").write_text(json.dumps({
        "module_frequency": {str(r): {genes[k]: value for k, value in values.items()}
                             for r, values in module_freq.items()},
        "gene_frequency": {genes[g]: {genes[k]: value for k, value in values.items()}
                           for g, values in gene_freq.items()},
        "gene_competitors": {genes[g]: [genes[k] for k in ids]
                             for g, ids in gene_competitors.items()},
    }, indent=2), encoding="utf-8")
    (output / "evidence_details.json").write_text(json.dumps({
        "module": {str(r): {genes[k]: result for k, result in engine.values.items() if result}
                   for r, engine in module_evidence.items()},
        "gene": {genes[g]: {genes[k]: result for k, result in engine.values.items() if result}
                 for g, engine in gene_evidence.items()},
    }, indent=2), encoding="utf-8")
    (output / "splits.json").write_text(json.dumps({
        "discovery_indices": discovery.tolist(), "inference_indices": inference.tolist(),
        "evidence_indices": evidence_indices.tolist(),
        "calibration_indices": calibration_indices.tolist(),
        "discovery_cell_ids": [cells[i] for i in discovery],
        "inference_cell_ids": [cells[i] for i in inference],
    }, indent=2), encoding="utf-8")
    return summary
