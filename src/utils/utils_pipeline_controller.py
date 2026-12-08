import project_configuration as cfg
import os
import pandas as pd
import shutil
from dataclasses import dataclass, field
from enum import Enum
from typing import Dict, List
import importlib
import json
from utils.utils_general import PathUtils
import utils.emit as emit
import datetime
import gates
import traceback

# data model + serde for two-level source data inspection/gap-recording.
# The goal is to allow analysis on incomplete data (mid-computational pipeline)


def _column_to_dict(col) -> dict:
    return {
        "name": col.name,
        "status": col.status.value,
        "present": col.present,
        "missing": col.missing,
        "reason": col.reason,
    }


def _column_from_dict(d):
    return ColumnReport(
        name=d["name"],
        status=ColumnLevel(d["status"]),
        present=d.get("present", []),
        missing=d.get("missing", []),
        reason=d.get("reason", ""),
    )


def _source_to_dict(source) -> dict:
    return {
        "source_name": source.source_name,
        "csv_status": source.csv_status.value,
        "reason": source.reason,
        "columns": {n: _column_to_dict(c) for n, c in source.columns.items()},
    }


def _source_from_dict(d):
    return SourceReport(
        source_name=d["source_name"],
        csv_status=CsvLevel(d["csv_status"]),
        reason=d.get("reason", ""),
        columns={n: _column_from_dict(c) for n, c in d.get("columns", {}).items()},
    )


def _format_source(source) -> list[str]:
    """prepares a message to report on"""
    lines = [
        f"  {source.source_name:15s} CSV={source.csv_status.value}"
        + (f"  ({source.reason})" if source.reason else "")
    ]
    if source.csv_status == CsvLevel.TOLERABLE and source.columns:
        wtvr = {}
        for col in source.columns.values():
            wtvr.setdefault(col.status.value, []).append(col.name)
        for st in ("perfect", "partial", "absent"):
            if st in wtvr:
                lines.append(f"    {st:8s} {wtvr[st]}")
    return lines


class RunMode(Enum):
    """user's choice on pass depth"""

    NO_FALLBACK = "no_fallback_pass"
    ALLOW_FALLBACK = "allow_fallback_pass"
    SUPERFICIAL = "superficial_pass"


class CsvLevel(Enum):
    """state of the CSV file"""

    ABSENT = "absent"
    EMPTY = "empty"
    CORRUPTED = "corrupted"
    TOLERABLE = "tolerable"  # approved for the columnlevel check


class ColumnLevel(Enum):
    """State of each CSV column"""

    PERFECT = "perfect"
    PARTIAL = "partial"  # values for some substituents are missing
    ABSENT = "absent"


@dataclass
class ColumnReport:
    name: str
    status: ColumnLevel
    present: List[str] = field(default_factory=list)  # present substituents
    missing: List[str] = field(default_factory=list)  # missing susbstituents
    reason: str = ""


@dataclass
class SourceReport:
    source_name: str
    csv_status: CsvLevel
    reason: str = ""
    columns: Dict[str, ColumnReport] = field(default_factory=dict)


@dataclass
class PipelineStatus:
    mode: RunMode
    targets: SourceReport
    sources: Dict[str, SourceReport] = field(default_factory=dict)

    def to_dict(self):
        return {
            "mode": self.mode.value,
            "targets": _source_to_dict(self.targets),
            "sources": {n: _source_to_dict(r) for n, r in self.sources.items()},
        }

    def save(self, path):
        with open(path, "w", encoding="utf-8") as f:
            json.dump(self.to_dict(), f, indent=2)

    @classmethod
    def load(cls, path):
        with open(path, encoding="utf-8") as f:
            d = json.load(f)
        return cls(
            mode=RunMode(d["mode"]),
            targets=_source_from_dict(d["targets"]),
            sources={n: _source_from_dict(s) for n, s in d["sources"].items()},
        )

    def summary(self) -> str:
        lines = [f"Pipeline status (mode: {self.mode.value}):"]
        lines.extend(_format_source(self.targets))
        for rep in self.sources.values():
            lines.extend(_format_source(rep))
        return "\n".join(lines)


def _inspect_csv_level(path):
    if not os.path.exists(path):
        return None, CsvLevel.ABSENT, f"{path} not found"

    try:
        with open(path, encoding="utf-8") as f:
            n_lines = sum(1 for _ in f)
    except Exception as e:
        return None, CsvLevel.CORRUPTED, f"read error: {e}"
    if n_lines < 2:
        return None, CsvLevel.EMPTY, f"{path} has no data rows"

    try:
        df = pd.read_csv(path)
    except Exception as e:
        return None, CsvLevel.CORRUPTED, f"parse error: {e}"
    if "Substituent" not in df.columns:
        return None, CsvLevel.CORRUPTED, f"{path} missing 'Substituent' column"

    return df, CsvLevel.TOLERABLE, ""


def _inspect_column_level(df, col_name, expected_subs):
    if col_name not in df.columns:
        return ColumnReport(
            name=col_name,
            status=ColumnLevel.ABSENT,
            present=[],
            missing=list(expected_subs),
            reason=f"header '{col_name}' missing",
        )

    values = dict(zip(df["Substituent"].astype(str), df[col_name]))
    present = [s for s in expected_subs if s in values and not pd.isna(values[s])]
    missing = [s for s in expected_subs if s not in values or pd.isna(values[s])]

    if not present:
        status, reason = ColumnLevel.ABSENT, "no values for any substituent"
    elif missing:
        status, reason = ColumnLevel.PARTIAL, ""
    else:
        status, reason = ColumnLevel.PERFECT, ""

    return ColumnReport(
        name=col_name, status=status, present=present, missing=missing, reason=reason
    )


def _inspect_source(source_name, csv_path, expected_columns):
    df, csv_status, reason = _inspect_csv_level(csv_path)
    report = SourceReport(source_name=source_name, csv_status=csv_status, reason=reason)
    if csv_status != CsvLevel.TOLERABLE:
        return report
    expected_subs = list(cfg.SUBSTITUENT_NAMES)
    for col in expected_columns:
        report.columns[col] = _inspect_column_level(df, col, expected_subs)
    return report


def inspect_targets(processed_dir):
    return _inspect_source(
        "targets",
        os.path.join(processed_dir, "targets.csv"),
        cfg.TARGET_NAMES,
    )


def _all_sources():
    """Descriptor sources are used as a control.
    Conditional are the added ones if MOnalizis is triggered"""

    sources = dict(cfg.DESCRIPTOR_SOURCES)
    sources.update(getattr(cfg, "CONDITIONAL_SOURCES", {}))
    return sources


def inspect_descriptor_source(source_name, processed_dir):
    spec = _all_sources()[source_name]

    return _inspect_source(
        source_name,
        os.path.join(processed_dir, spec["file"]),
        spec["columns"],
    )


def inspect_pipeline(processed_dir, mode=RunMode.ALLOW_FALLBACK):

    return PipelineStatus(
        mode=mode,
        targets=inspect_targets(processed_dir),
        sources={
            name: inspect_descriptor_source(name, processed_dir)
            for name in _all_sources()
        },
    )


def has_csv_data(path):
    """has cvs data if openable and has a header and at least one row"""
    if not os.path.exists(path):
        return False
    try:
        with open(path, encoding="utf-8") as f:
            return sum(1 for _ in f) >= 2
    except Exception:
        return False


def _per_cell_merge(processed_path, ready_path):
    if not has_csv_data(ready_path):
        return False
    try:
        proc = pd.read_csv(processed_path)
        ready = pd.read_csv(ready_path)
    except Exception as e:
        emit.log(f"WARNING: merge skipped ({processed_path}): {e}")
        return False
    if "Substituent" not in proc.columns or "Substituent" not in ready.columns:
        return False
    if proc["Substituent"].nunique() != len(proc):
        return False
    before = int(proc.drop(columns=["Substituent"]).isna().sum().sum())
    if before == 0:
        return False
    merged = (
        proc.set_index("Substituent")
        .combine_first(ready.set_index("Substituent"))
        .reset_index()
    )
    after = int(merged.drop(columns=["Substituent"]).isna().sum().sum())
    if after < before:
        merged.to_csv(processed_path, index=False)
        emit.both(f"Merged {before - after} gap(s) into {emit.short(processed_path)}")
        return True
    return False


def ensure_processed(
    processed_dir,
    ready_dir,
    step_name,
    files,
    primitive=None,
    mode=RunMode.ALLOW_FALLBACK,
):
    """merges ready data to fill gaps from the current processing run.
    Allows not to rerun processing everytime if source files are added"""
    all_present = all(has_csv_data(os.path.join(processed_dir, f)) for f in files)

    if not all_present and mode != RunMode.SUPERFICIAL and primitive is not None:
        emit.both(f"\nGenerating {step_name}...")
        try:
            primitive()
        except Exception as e:
            short = str(e).splitlines()[0] if str(e) else type(e).__name__
            emit.terminal(f"WARNING: {step_name} generation failed: {short}")
            emit.log(
                f"WARNING: {step_name} generation failed:\n{traceback.format_exc()}"
            )

    for f in files:
        dst = os.path.join(processed_dir, f)
        src = os.path.join(ready_dir, f)

        if not has_csv_data(dst):
            if mode == RunMode.NO_FALLBACK and primitive is not None:
                emit.both(f"\nWARNING: {step_name} incomplete: {f}")
                continue
            if has_csv_data(src):
                shutil.copy(src, dst)
                emit.both(f"\nUsing {emit.short(src)}")
            else:
                emit.both(f"\nWARNING: no fallback available for {f}")
            continue

        if mode == RunMode.ALLOW_FALLBACK:
            _per_cell_merge(dst, src)


# preflight helpers


def _ready_coverage(ready_dir) -> set:
    targets_path = os.path.join(ready_dir, "targets.csv")
    if not has_csv_data(targets_path):
        return set()
    try:
        cols = set(pd.read_csv(targets_path, nrows=0).columns)
    except Exception as e:
        emit.log(f"\nWARNING: could not read {targets_path}: {e}")
        return set()
    covered = set()
    for col, pair in cfg.TARGET_TO_STATES.items():
        if col in cols:
            covered.update(pair)
    return covered


def _raw_states_present(raw_dir) -> set:
    present = set()
    for state_sem in cfg.STATES:
        folder = cfg.STATE_FOLDERS[state_sem]
        state_dir = os.path.join(raw_dir, folder)
        if os.path.isdir(state_dir) and any(
            f.endswith(cfg.LOG_EXTENSION) for f in os.listdir(state_dir)
        ):
            present.add(state_sem)
    return present


def _predict_substituent_gaps(raw_dir):
    """For each state folder, list substituents in SUBSTITUENT_NAMES that have no .log there.
    Skips states whose folder doesn't exist"""
    predicted = []
    for state_sem in cfg.STATES:
        folder = cfg.STATE_FOLDERS[state_sem]
        folder_path = os.path.join(raw_dir, folder)
        if not os.path.isdir(folder_path):
            continue
        present = set()
        for fname in os.listdir(folder_path):
            if not fname.endswith(cfg.LOG_EXTENSION):
                continue
            present.add(PathUtils.extract_substituent_from_filename(fname, folder))
        missing = [s for s in cfg.SUBSTITUENT_NAMES if s not in present]
        if missing:
            predicted.append((state_sem, missing))
    return predicted


# preflight


def preflight_check(raw_dir, ready_dir, mode=RunMode.ALLOW_FALLBACK):
    """Checks if the folder structure is consistent with the project_configuration.py file.
    Caught problems raise runtime error.
    """
    missing_order = [s for s in cfg.ORDER_ENTRY if s not in cfg.STATES]
    if missing_order:
        raise RuntimeError(
            f"PROBLEM WITH project_configuration.py FILE!! STATES is missing the "
            f"states required by ORDER_ENTRY: {missing_order}."
        )

    missing_prefix = [s for s in cfg.STATES if s not in cfg.COLUMN_PREFIX]
    if missing_prefix:
        raise RuntimeError(
            f"PROBLEM WITH project_configuration.py FILE!! COLUMN_PREFIX is missing "
            f"prefixes for STATES entries: {missing_prefix}."
        )

    prefixes = [cfg.COLUMN_PREFIX[s] for s in cfg.STATES]
    if len(prefixes) != len(set(prefixes)):
        dupes = sorted({p for p in prefixes if prefixes.count(p) > 1})
        raise RuntimeError(
            f"PROBLEM WITH project_configuration.py FILE!! COLUMN_PREFIX has duplicate "
            f"values among STATES: {dupes}."
        )

    missing_folder = [s for s in cfg.STATES if s not in cfg.STATE_FOLDERS]
    if missing_folder:
        raise RuntimeError(
            f"PROBLEM WITH project_configuration.py FILE!! STATE_FOLDERS is missing "
            f"folders for STATES entries: {missing_folder}."
        )

    bad_sep = [s for s in cfg.STATES if cfg.PREFIX_SEPARATOR in cfg.COLUMN_PREFIX[s]]
    if bad_sep:
        raise RuntimeError(
            f"PROBLEM WITH project_configuration.py FILE!! COLUMN_PREFIX values must "
            f"not contain '{cfg.PREFIX_SEPARATOR}'. Offenders: {bad_sep}."
        )

    bad_eq = [s for s in cfg.STATES_IN_EQUILIBRIUM if s not in cfg.ORDER_ENTRY]
    if bad_eq:
        raise RuntimeError(
            f"PROBLEM WITH project_configuration.py FILE!! STATES_IN_EQUILIBRIUM "
            f"contains states not in ORDER_ENTRY: {bad_eq}."
        )

    bad_lg = [s for s in (cfg.LEAVING_GROUP or {}) if s not in cfg.STATES]
    if bad_lg:
        raise RuntimeError(
            f"PROBLEM WITH project_configuration.py FILE!! LEAVING_GROUP "
            f"contains states not in STATES: {bad_lg}."
        )

    bad_ts = [s for s in cfg.TS_STATES if s not in cfg.STATES]
    if bad_ts:
        raise RuntimeError(
            f"PROBLEM WITH project_configuration.py FILE!! TS_STATES contains "
            f"states not in STATES: {bad_ts}."
        )

    if cfg.PREFIX_SEPARATOR in cfg.COLUMN_PREFIX.get("fragment", ""):
        raise RuntimeError(
            f"PROBLEM WITH project_configuration.py FILE!! COLUMN_PREFIX['fragment'] "
            f"must not contain '{cfg.PREFIX_SEPARATOR}'."
        )

    emit.both(f"\nPreflight TARGETS report (mode: {mode.value}) :")

    if mode == RunMode.NO_FALLBACK:
        present = _raw_states_present(raw_dir)
        state_missing = [s for s in cfg.STATES if s not in present]
        predicted = _predict_substituent_gaps(raw_dir)

        if not state_missing and not predicted:
            emit.both("✓ all expected source files are present")
            return

        if state_missing:
            emit.both(f"WARNING: states with no raw logs : {state_missing}")
            emit.both("Corresponding targets will be NaN.")
        if predicted:
            emit.both(
                "Predicted raw gaps (will remain NaN — no fallback in this mode) :"
            )
            for state_sem, missing_subs in predicted:
                emit.both(f"  {state_sem}: {missing_subs}")
        return

    if mode == RunMode.SUPERFICIAL:
        covered = _ready_coverage(ready_dir)
        missing = [s for s in cfg.STATES if s not in covered]
        if missing:
            emit.both(
                f"WARNING: states not covered by ready_csv/targets.csv: {missing}"
            )
            emit.both("Corresponding targets will be NaN.")
        else:
            emit.both("✓ every state is covered by ready_csv")
        return

    present = _raw_states_present(raw_dir)
    covered = _ready_coverage(ready_dir)
    predicted = _predict_substituent_gaps(raw_dir)

    state_uncovered = [s for s in cfg.STATES if s not in present and s not in covered]

    if not state_uncovered and not predicted:
        emit.both("✓ all expected source files are present")
        return

    if predicted:
        emit.both("Predicted raw gaps (will fill from ready_csv where available) :")
        for state_sem, missing_subs in predicted:
            emit.both(f"  {state_sem}: {missing_subs}")
    if state_uncovered:
        emit.both(
            f"WARNING: states with neither raw logs nor ready_csv coverage: {state_uncovered}"
        )
        emit.both("Corresponding targets will be NaN.")


def _resolve_primitive(ref, output_dir):
    if ref is None:
        return None
    module_name, func_name = ref.rsplit(".", 1)
    mod = importlib.import_module(module_name)
    fn = getattr(mod, func_name)
    return lambda: fn(output_dir=output_dir)


def build_descriptors_csv(processed_dir, output_path="descriptors.csv"):
    merged = None
    missing_sources = []
    all_sources = {**cfg.DESCRIPTOR_SOURCES, **getattr(cfg, "CONDITIONAL_SOURCES", {})}
    for src_name, spec in all_sources.items():
        path = os.path.join(processed_dir, spec["file"])
        if not has_csv_data(path):
            if src_name in cfg.DESCRIPTOR_SOURCES:
                missing_sources.append(src_name)
            continue
        df = pd.read_csv(path)
        if "Substituent R" in df.columns:
            df.rename(columns={"Substituent R": "Substituent"}, inplace=True)
        if "Substituent" not in df.columns:
            missing_sources.append(f"{src_name} (no Substituent column)")
            continue
        merged = (
            df if merged is None else merged.merge(df, on="Substituent", how="outer")
        )

    if merged is None:
        emit.both(
            "WARNING: no descriptor sources available; descriptors.csv not written"
        )
        return None

    if missing_sources:
        emit.both(
            f"\nWARNING: descriptor sources missing or unusable: {missing_sources}"
        )

    desired = ["Substituent"] + cfg.DESCRIPTOR_NAMES
    df = merged[[c for c in desired if c in merged.columns]]
    df = df.sort_values("Substituent").reset_index(drop=True)

    nan_report = []
    for col in cfg.DESCRIPTOR_NAMES:
        if col in df.columns and df[col].isna().any():
            n = int(df[col].isna().sum())
            nan_report.append(f"  {col}: {n} NaN(s)")
    if nan_report:
        emit.terminal(
            f"\nWARNING: descriptors.csv contains NaN in {len(nan_report)} column(s)"
        )
        emit.log("WARNING: descriptors.csv NaN detail:")
        emit.log("\n".join(nan_report))

    out = os.path.join(processed_dir, output_path)
    df.to_csv(out, index=False)
    emit.both(f"\nCreated {emit.short(out)}")
    return df


def build_targets_csv(processed_dir, output_path="targets.csv"):
    path = os.path.join(processed_dir, output_path)
    if not has_csv_data(path):
        emit.both(f"\nWARNING: targets.csv not found or empty; skipping re-sort")
        return None
    df = pd.read_csv(path)
    if "Substituent" not in df.columns:
        emit.both(f"\nWARNING: targets.csv has no Substituent column; skipping re-sort")
        return None
    df = df.sort_values("Substituent").reset_index(drop=True)
    df.to_csv(path, index=False)
    emit.log(f"\nRe-sorted {path}")
    return df


def _clean_processed_csvs(processed_dir, preserve=()):
    """deletes all CSVs so generation always reflects current raw state.
    Files in `preserve` are kept.
    Does not delete non-CSV files"""
    if not os.path.isdir(processed_dir):
        return
    preserved = set(preserve)
    removed = 0
    for f in os.listdir(processed_dir):
        if f.endswith(".csv") and f not in preserved:
            try:
                os.remove(os.path.join(processed_dir, f))
                removed += 1
            except OSError as e:
                emit.log(f"WARNING: could not remove {f}: {e}")
    if removed:
        emit.both(f"Cleared {removed} CSV(s) from {emit.short(processed_dir)}")


class PipelineController:

    def __init__(
        self,
        mode=RunMode.ALLOW_FALLBACK,
        processed_dir=None,
        ready_dir=None,
        raw_dir=None,
    ):
        self.mode = mode
        self.root_dir = PathUtils.find_root_dir(cfg.ROOT_DIR_NAME)
        self.processed_dir = processed_dir or os.path.join(
            self.root_dir, cfg.PROCESSED_DIR
        )
        try:
            os.makedirs(self.processed_dir, exist_ok=True)
        except OSError:
            pass
        self.ready_dir = ready_dir or os.path.join(self.root_dir, cfg.READY_CSV_DIR)
        self.raw_dir = raw_dir or os.path.join(self.root_dir, cfg.RAW_DIR)
        self.gate = gates.GateChain(cfg.GATE_STAGES, cfg.GATE_MANUAL_OVERRIDES)
        self.gate_results = []

    def preflight(self):
        preflight_check(self.raw_dir, self.ready_dir, mode=self.mode)

    def process(self, skip_sources=None, only_sources=None, clean=True):
        """
        Runs primitives.
        clean=True clears the old CSV files, only_sources overrides skip_sources
        """
        skip = set(skip_sources or [])
        only = set(only_sources) if only_sources is not None else None

        os.makedirs(self.processed_dir, exist_ok=True)

        if clean and self.mode != RunMode.SUPERFICIAL:
            static_files = set()
            for spec in cfg.DESCRIPTOR_SOURCES.values():
                if spec.get("primitive_ref") is None:
                    static_files.add(spec["file"])
            if cfg.PES_SOURCE.get("primitive_ref") is None:
                static_files.update(cfg.PES_SOURCE.get("files", []))
            _clean_processed_csvs(self.processed_dir, preserve=static_files)

        sources = {"PES": cfg.PES_SOURCE, **cfg.DESCRIPTOR_SOURCES}

        if hasattr(cfg, "CONDITIONAL_SOURCES"):
            sources.update(cfg.CONDITIONAL_SOURCES)

        for step_name, spec in sources.items():
            if step_name in skip:
                continue
            if only is not None and step_name not in only:
                continue

            files = spec.get("files") or [spec["file"]]
            prim = None
            if self.mode != RunMode.SUPERFICIAL:
                prim = _resolve_primitive(spec.get("primitive_ref"), self.processed_dir)
            ensure_processed(
                self.processed_dir,
                self.ready_dir,
                step_name,
                files,
                primitive=prim,
                mode=self.mode,
            )

    def build_final_csvs(self):
        build_descriptors_csv(self.processed_dir)
        build_targets_csv(self.processed_dir)

    def inspect(self):
        return inspect_pipeline(self.processed_dir, mode=self.mode)

    def run_gate(self, stage_index):
        df = gates.load_data(self.processed_dir)
        result = self.gate.run_stage(stage_index, df)
        self.gate_results.append(result)
        self.gate.report(
            save_file=os.path.join(
                self.processed_dir, f"gate_stage_{stage_index}_report.txt"
            )
        )
        json_path = os.path.join(self.processed_dir, "gate_results.json")
        with open(json_path, "w") as f:
            json.dump(self.gate.to_json_dict(), f, indent=2)
        emit.log(f"Gate JSON: {json_path}")
        return result

    def run(self):
        log_path = os.path.join(self.processed_dir, "run.log")
        log_fh = open(log_path, "a", encoding="utf-8")
        emit.configure(log_fh, self.root_dir)
        try:
            emit.log(f"\nPipeline run {datetime.datetime.now()}\n")
            self.preflight()

            conditional_names = list(getattr(cfg, "CONDITIONAL_SOURCES", {}).keys())
            self.process(skip_sources=conditional_names)
            self.build_final_csvs()
            status = self.inspect()

            if status.targets.csv_status == CsvLevel.TOLERABLE:
                self.run_gate(0)

                if self.gate.unresolved:
                    emit.terminal(
                        f"\nStage 1 leaves {len(self.gate.unresolved)} target(s) "
                        f"unresolved: {self.gate.unresolved}"
                    )
                    emit.terminal("Running monalize...")
                    self.process(only_sources=conditional_names, clean=False)
                    self.build_final_csvs()
                    self.run_gate(1)
                    status = self.inspect()
            else:
                emit.terminal(
                    f"Skipping gate: targets.csv status = {status.targets.csv_status.value}"
                )

            status_path = os.path.join(self.processed_dir, "pipeline_status.json")
            status.save(status_path)
            emit.terminal(f"\nStatus saved to {emit.short(status_path)}")
            emit.terminal(f"Run log written to {emit.short(log_path)}")
            return status, self.gate_results
        finally:
            emit.reset()
            log_fh.close()
