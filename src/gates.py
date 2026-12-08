from dataclasses import dataclass, field
from collections import Counter
import numpy as np
import pandas as pd
import project_configuration as cfg
import utils.emit as emit
from utils.utils_statistical import RegressionUtils, DescriptorDiagnostics

SIGMA_NAME = "sigma_p-H"
CLASSICAL_POOL = {SIGMA_NAME, "E_HL"}


def load_data(processed_dir):
    targets = pd.read_csv(f"{processed_dir}/targets.csv")
    descriptors = pd.read_csv(f"{processed_dir}/descriptors.csv")
    df = targets.merge(descriptors, on="Substituent", how="outer")
    _add_composite_descriptors(df)
    return df


def _add_composite_descriptors(df):
    composites = getattr(cfg, "COMPOSITE_DESCRIPTORS", {}) or {}
    for name, components in composites.items():
        if not components:
            continue
        missing = [c for c in components if c not in df.columns]
        if missing:
            emit.log(f"Composite '{name}' skipped; missing columns: {missing}")
            continue
        df[name] = sum(coeff * df[col] for col, coeff in components.items())


def _pair_to_str(key):
    return f"{key[0]}+{key[1]}" if isinstance(key, (tuple, list)) else str(key)


@dataclass
class TargetResult:
    target: str
    stage: str
    n: int
    q2_single: dict
    q2_pair: dict
    stats_single: dict
    stats_pair: dict
    r_pair: dict
    resid_corr: dict
    best_single_name: str | None
    best_single_q2: float
    best_pair_name: tuple | None
    best_pair_q2: float
    best_model_name: str | None
    best_model_family: str | None
    best_model_q2: float
    flags: set = field(default_factory=set)


@dataclass
class StageResult:
    stage: dict
    results: list
    resolved: list
    unresolved: list


class GateChain:
    """Runs the univariate-first statistical protocol on a set of targets."""

    def __init__(self, stages, thresholds=None, manual_overrides=None):
        self.stages = stages
        self.thresholds = thresholds or cfg.GATE_THRESHOLDS
        self.manual_overrides = manual_overrides or {}
        self.history = []
        self.unresolved = []

    def run_stage(self, stage_index, df):
        stage = self.stages[stage_index]
        eval_targets = list(cfg.GATE_TARGETS or cfg.TARGET_NAMES)

        results = []
        for target in eval_targets:
            if target in self.manual_overrides:
                r = self._empty_result(target, stage)
                r.flags = {self.manual_overrides[target]}
            else:
                r = self._evaluate_target(df, target, stage)
            results.append(r)

        resolved = [r.target for r in results if "RESOLVED" in r.flags]
        unresolved = [r.target for r in results if "RESOLVED" not in r.flags]

        sr = StageResult(stage, results, resolved, unresolved)
        self.history.append(sr)
        self.unresolved = unresolved
        return sr

    def _raw_pool(self, stage):
        pool = stage.get("d1_candidates") or [stage.get("d1")] + stage.get("d2_candidates", [])
        return [d for d in dict.fromkeys(pool) if d]

    def _resolve_pool(self, stage, df):
        pool = self._raw_pool(stage)
        available = df.columns if hasattr(df, "columns") else df.keys()
        pool = [d for d in pool if d in available]
        req = None if stage.get("d1_candidates") else stage.get("d1")
        return pool, req

    def _evaluate_target(self, df, target, stage):
        T = self.thresholds
        if target not in df.columns:
            return self._empty_result(target, stage)

        pool, req = self._resolve_pool(stage, df)
        if not pool:
            return self._empty_result(target, stage)

        q2_single, stats_single = {}, {}
        for d in pool:
            stats, _ = self._q2_stats(df, target, [d])
            if stats and np.isfinite(stats["Q2"]):
                q2_single[d] = stats["Q2"]
                stats_single[d] = stats

        q2_pair, stats_pair, r_pair = {}, {}, {}
        for i, a in enumerate(pool):
            for b in pool[i + 1:]:
                if req and req not in (a, b):
                    continue
                key = (a, b)
                r = DescriptorDiagnostics.pairwise_r(df, a, b)
                r_pair[key] = r
                # collinearity filter
                if np.isfinite(r) and abs(r) >= T["collinear_r"]:
                    continue
                stats, _ = self._q2_stats(df, target, [a, b])
                if stats and np.isfinite(stats["Q2"]):
                    q2_pair[key] = stats["Q2"]
                    stats_pair[key] = stats

        best_single_name = max(q2_single, key=q2_single.get) if q2_single else None
        best_single_q2 = q2_single[best_single_name] if best_single_name else np.nan
        best_pair_name = max(q2_pair, key=q2_pair.get) if q2_pair else None
        best_pair_q2 = q2_pair[best_pair_name] if best_pair_name else np.nan

        # bivariate must beat the best single descriptor by signature_jump (0.20) to win
        pair_wins = (
            np.isfinite(best_pair_q2) and np.isfinite(best_single_q2)
            and (best_pair_q2 - best_single_q2) >= T["signature_jump"]
        )

        if pair_wins:
            best_model_name = f"pair:{_pair_to_str(best_pair_name)}"
            best_model_family = "pair"
            best_model_q2 = best_pair_q2
        elif best_single_name:
            best_model_name = f"single:{best_single_name}"
            best_model_family = "single"
            best_model_q2 = best_single_q2
        else:
            best_model_name, best_model_family, best_model_q2 = None, None, np.nan

        result = TargetResult(
            target=target, stage=stage["name"], n=len(df[[target] + pool].dropna()),
            q2_single=q2_single, q2_pair=q2_pair, stats_single=stats_single, stats_pair=stats_pair,
            r_pair=r_pair, resid_corr=self._residual_correlations(df, target, pool),
            best_single_name=best_single_name, best_single_q2=best_single_q2,
            best_pair_name=best_pair_name, best_pair_q2=best_pair_q2,
            best_model_name=best_model_name, best_model_family=best_model_family, best_model_q2=best_model_q2
        )
        result.flags = self._compute_flags(result)
        return result

    def _empty_result(self, target, stage):
        return TargetResult(
            target=target, stage=stage["name"], n=0, q2_single={}, q2_pair={},
            stats_single={}, stats_pair={}, r_pair={}, resid_corr={},
            best_single_name=None, best_single_q2=np.nan, best_pair_name=None,
            best_pair_q2=np.nan, best_model_name=None, best_model_family=None,
            best_model_q2=np.nan, flags={"UNRESOLVED"}
        )

    @staticmethod
    def _q2_stats(df, target, descriptors):
        cols = [target] + list(descriptors)
        if not all(c in df.columns for c in cols):
            return None, 0
        sub = df[cols].dropna()
        if len(sub) < 5:
            return None, len(sub)
        
        s = RegressionUtils.fit_model(sub[target].values, sub[list(descriptors)].values)
        stats = {k: float(s[k]) for k in ("R2", "Adj_R2", "Q2", "AIC", "BIC")}
        stats["n"] = int(len(sub))
        return stats, len(sub)

    @staticmethod
    def _residual_correlations(df, target, pool):
        if SIGMA_NAME not in df.columns or target not in df.columns:
            return {}
        cols = [target, SIGMA_NAME] + [c for c in pool if c in df.columns and c not in (SIGMA_NAME, target)]
        sub = df[cols].dropna()
        if len(sub) < 5:
            return {}
        
        stats = RegressionUtils.fit_model(sub[target].values, sub[[SIGMA_NAME]].values)
        residuals = sub[target].values - stats["y_pred"]
        
        corr = {}
        for c in cols:
            if c in (SIGMA_NAME, target):
                continue
            r = float(np.corrcoef(residuals, sub[c].values)[0, 1])
            if np.isfinite(r):
                corr[c] = r
        return corr

    def _compute_flags(self, m):
        """Classifies the target based on the sigma and site-density performance"""
        T = self.thresholds
        flags = set()
        sig_q2 = m.q2_single.get(SIGMA_NAME, np.nan)
        best_q2 = m.best_model_q2

        # Sigma performance flags
        if np.isfinite(sig_q2):
            if sig_q2 >= T["resolved"]:
                flags.add("SIGMA_RESOLVED")
            elif sig_q2 >= T["partial"]:
                flags.add("SIGMA_PARTIAL")
            elif sig_q2 < 0:
                # Sigma predicts the wrong trend (anti-informative)
                if best_q2 >= T["resolved"]:
                    flags.add("SIGMA_INVERTED")
                elif best_q2 >= T["signature_sanity"]:
                    flags.add("SIGMA_INVERTED_PARTIAL")
                else:
                    flags.add("SIGMA_INVERTED_WEAK")
            else:
                flags.add("SIGMA_WEAK")

        # winning descriptor flags
        if m.best_single_name == SIGMA_NAME:
            flags.add("BEST_SIGMA")
        elif m.best_single_name == "E_HL":
            flags.add("BEST_E_HL")
        elif m.best_single_name:
            flags.add("BEST_SITE_DENSITY")
            if m.best_single_q2 >= T["resolved"]:
                flags.add("SITE_DENSITY_RESOLVED")
            elif m.best_single_q2 >= T["signature_sanity"]:
                flags.add("SITE_DENSITY_PARTIAL")

        # overall result
        flags.add("RESOLVED" if best_q2 >= T["resolved"] else "UNRESOLVED")

        # bivariate case flags
        if m.best_model_family == "pair":
            flags.add("PAIR_WINNER")
            if (m.best_pair_q2 - m.best_single_q2) >= T["signature_jump"]:
                flags.add("PAIR_SURGE")
            else:
                flags.add("PAIR_MODEST")
        elif m.best_model_family == "single":
            flags.add("SINGLE_WINNER")

        return flags

    def report(self, save_file=None):
        lines = []

        def LOG(msg=""):
            lines.append(msg)
            emit.log(msg)

        def fmt(v):
            return f"{v:.3f}" if np.isfinite(v) else "-"

        PRIMARY = [
            "SIGMA_RESOLVED", "SIGMA_PARTIAL", "SIGMA_INVERTED",
            "SIGMA_INVERTED_PARTIAL", "SIGMA_INVERTED_WEAK", "SIGMA_WEAK",
            "SITE_DENSITY_RESOLVED", "SITE_DENSITY_PARTIAL",
        ]

        emit.terminal("\nGate Report")

        for i, res in enumerate(self.history):
            st = res.stage
            pool = self._raw_pool(st)
            LOG(f"\nStage {i}: {st['name']}  ({st.get('description', '')})")
            LOG(f"  pool = {pool}")
            LOG(
                f"  thresholds: resolved>={self.thresholds['resolved']}, "
                f"partial>={self.thresholds['partial']}, "
                f"signature_jump>={self.thresholds['signature_jump']}, "
                f"signature_sanity>={self.thresholds['signature_sanity']}, "
                f"collinear_r>={self.thresholds['collinear_r']}"
            )

            primary_counts = Counter()
            pair_winners = []
            for m in res.results:
                for p in PRIMARY:
                    if p in m.flags:
                        primary_counts[p] += 1
                        break
                if "PAIR_WINNER" in m.flags:
                    pair_winners.append(m.target)

            LOG(f"  classification counts: {dict(primary_counts)}")
            LOG(f"  pair winners: {pair_winners or '(none)'}")
            LOG(f"  overall resolved: {len(res.resolved)} / {len(res.results)}")

            for m in res.results:
                LOG(f"\n  {m.target}  (n={m.n})")
                LOG(f"    sigma Q2 = {fmt(m.q2_single.get(SIGMA_NAME, np.nan))}")
                if m.best_single_name:
                    LOG(f"    best single ({m.best_single_name}) = {fmt(m.best_single_q2)}")
                if m.best_pair_name:
                    LOG(f"    best pair ({_pair_to_str(m.best_pair_name)}) = {fmt(m.best_pair_q2)}")
                if m.resid_corr:
                    top = sorted(m.resid_corr.items(), key=lambda x: -abs(x[1]))[:3]
                    LOG("    resid corr: " + "  ".join(f"{k}:{fmt(v)}" for k, v in top))
                LOG(f"    FLAGS: {', '.join(sorted(m.flags)) or '(none)'}")

            LOG(f"\n  Resolved:   {res.resolved or '(none)'}")
            LOG(f"  Unresolved: {res.unresolved or '(none)'}")

        LOG(f"\n{'-' * 40}")
        if self.unresolved:
            LOG(f"FINAL: {len(self.unresolved)} target(s) unresolved: {self.unresolved}")
            emit.terminal(f"\nUnresolved: {self.unresolved}")
        else:
            LOG("FINAL: all targets resolved")
            emit.terminal("\nAll targets resolved")
        LOG(f"{'=' * 40}\n")

        if save_file:
            with open(save_file, "w", encoding="utf-8") as f:
                f.write("\n".join(lines))
            emit.terminal(f"Gate report saved to {emit.short(save_file)}")
        return lines

    def to_json_dict(self):
        def clean_num(v):
            if isinstance(v, (float, np.floating)):
                return float(v) if np.isfinite(v) else None
            if isinstance(v, (int, np.integer)):
                return int(v)
            return v

        stages_out = []
        for sr in self.history:
            results_out = []
            for r in sr.results:
                res_dict = {
                    "target": r.target,
                    "stage": r.stage,
                    "n": r.n,
                    "best_single_name": r.best_single_name,
                    "best_single_q2": clean_num(r.best_single_q2),
                    "best_pair_name": list(r.best_pair_name) if r.best_pair_name else None,
                    "best_pair_q2": clean_num(r.best_pair_q2),
                    "best_model_name": r.best_model_name,
                    "best_model_family": r.best_model_family,
                    "best_model_q2": clean_num(r.best_model_q2),
                    "flags": sorted(r.flags),
                }
                
                for key, val in [("q2_single", r.q2_single), ("q2_pair", r.q2_pair), 
                                 ("stats_single", r.stats_single), ("stats_pair", r.stats_pair), 
                                 ("r_pair", r.r_pair), ("resid_corr", r.resid_corr)]:
                    if key in ("q2_single", "resid_corr"):
                        res_dict[key] = {k: clean_num(v) for k, v in val.items()}
                    elif key == "q2_pair":
                        res_dict[key] = {_pair_to_str(k): clean_num(v) for k, v in val.items()}
                    elif key == "r_pair":
                        res_dict[key] = {_pair_to_str(k): clean_num(v) for k, v in val.items()}
                    else:
                        # stats_single and stats_pair
                        out_stats = {}
                        for s_key, s_val in val.items():
                            out_stats[s_key] = {k: clean_num(v) for k, v in s_val.items()}
                        if key == "stats_pair":
                            out_stats = {_pair_to_str(k): v for k, v in out_stats.items()}
                        res_dict[key] = out_stats
                        
                results_out.append(res_dict)

            stages_out.append({
                "name": sr.stage["name"],
                "description": sr.stage.get("description", ""),
                "d1": sr.stage.get("d1"),
                "d2_candidates": list(sr.stage.get("d2_candidates", [])),
                "d1_candidates": list(sr.stage.get("d1_candidates", [])),
                "results": results_out,
            })

        return {
            "thresholds": dict(self.thresholds),
            "stages": stages_out,
            "unresolved": list(self.unresolved),
        }