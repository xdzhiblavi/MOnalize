import project_configuration as cfg
import os
import utils.emit as emit
from utils.utils_general import PathUtils, CsvIO
from utils.utils_processing import GoodVibesRunner, GoodVibesError, LogFileParser
import pandas as pd

HARTREE_TO_KCAL_PER_MOLE = 627.5095


# terminal bars
def _bar(label, current, total, width=30):
    filled = int(width * current / total)
    bar = "#" * filled + " " * (width - filled)
    print(f"\r  {label}: [{bar}] {current}/{total}", end="", flush=True)


class EnergyProfileAnalyzer:
    """Extracts absolute energies from raw state folders and builds relative energy targets"""

    def __init__(self, raw_dir=None):
        if raw_dir is None:
            raw_dir = os.path.join(
                PathUtils.find_root_dir(cfg.ROOT_DIR_NAME), cfg.RAW_DIR
            )
        self.raw_dir = raw_dir
        self.state_folders = [cfg.STATE_FOLDERS[s] for s in cfg.STATES]
        self.goodvibes_runner = GoodVibesRunner()

    @staticmethod
    def _raw_state_to_col(state):
        reverse = {v: k for k, v in cfg.STATE_FOLDERS.items()}
        return cfg.COLUMN_PREFIX.get(reverse.get(state), state)

    @staticmethod
    def _extract_substituent_for(folder, filename):
        base = filename
        if base.endswith(cfg.LOG_EXTENSION):
            base = base[: -len(cfg.LOG_EXTENSION)]

        for state, lg_name in cfg.LEAVING_GROUP.items():
            if lg_name and folder == cfg.STATE_FOLDERS.get(state) and base == lg_name:
                return lg_name

        for suffix in cfg.PHENO_SUFFIXES:
            prefix = suffix + cfg.PREFIX_SEPARATOR
            if base.startswith(prefix):
                return base[len(prefix) :]

        frag_prefix = cfg.STATE_FOLDERS["fragment"] + cfg.PREFIX_SEPARATOR
        if folder == cfg.STATE_FOLDERS["fragment"] and base.startswith(frag_prefix):
            return base[len(frag_prefix) :]

        return PathUtils.extract_substituent_from_filename(filename, folder)

    def extract_all_data(self):
        all_files_data = []
        if not os.path.isdir(self.raw_dir):
            emit.both(f"WARNING: raw directory '{emit.short(self.raw_dir)}' not found")
            return all_files_data

        for folder in sorted(os.listdir(self.raw_dir)):
            folder_path = os.path.join(self.raw_dir, folder)
            if not os.path.isdir(folder_path):
                continue

            log_files = sorted(
                f for f in os.listdir(folder_path) if f.endswith(cfg.LOG_EXTENSION)
            )
            if not log_files:
                emit.log(f"  {folder}: contains 0 {cfg.LOG_EXTENSION} files")
                continue

            total = len(log_files)
            for i, filename in enumerate(log_files, 1):
                _bar(folder, i, total)

                filepath = os.path.join(folder_path, filename)
                parser = LogFileParser(filepath)
                charge, mult, num_imfreq = parser.parse()
                substituent = self._extract_substituent_for(folder, filename)

                emit.log(f"Processing {folder}/{filename} -> {substituent}")

                try:
                    result = self.goodvibes_runner.run(filepath)
                except GoodVibesError as e:
                    emit.log(f"Warning: {e}")
                    continue
                if result is None:
                    emit.log(
                        f"Warning: GoodVibesRunner.run returned None for {filepath}"
                    )
                    continue

                E, qhG = result

                all_files_data.append(
                    {
                        "Name": filename,
                        "Subdir": folder,
                        "Substituent": substituent,
                        "Charge": charge,
                        "Multiplicity": mult,
                        "NumImFreq": num_imfreq,
                        "Energy": E,
                        "qhG": qhG,
                        "FilePath": filepath,
                    }
                )

            print()  # for all progress bars to stack up in terminal

        return all_files_data

    def _apply_leaving_group_correction(self, all_data):
        """
        adds the leaving-group energy to the states listed in cfg.LEAVING_GROUP_STATES.
        """
        if not cfg.LEAVING_GROUP:
            return all_data

        folder_to_lg = {
            cfg.STATE_FOLDERS[state]: lg_name
            for state, lg_name in cfg.LEAVING_GROUP.items()
            if lg_name is not None
        }
        if not folder_to_lg:
            return all_data

        lg_by_folder = {}
        for entry in all_data:
            folder = entry["Subdir"]
            if folder in folder_to_lg and entry["Substituent"] == folder_to_lg[folder]:
                lg_by_folder[folder] = (entry["Energy"], entry["qhG"])

        missing_folders = set(folder_to_lg.keys()) - set(lg_by_folder.keys())
        if missing_folders:
            for folder in sorted(missing_folders):
                emit.both(
                    f"WARNING: leaving group '{folder_to_lg[folder]}' missing for folder "
                    f"'{folder}'. That state will be dropped from all substituents."
                )
            all_data = [e for e in all_data if e["Subdir"] not in missing_folders]

        for entry in all_data:
            folder = entry["Subdir"]
            if folder not in lg_by_folder:
                continue
            if entry["Substituent"] == folder_to_lg[folder]:
                continue

            lg_E, lg_G = lg_by_folder[folder]
            if entry["Energy"] is not None and lg_E is not None:
                entry["Energy"] += lg_E
            if entry["qhG"] is not None and lg_G is not None:
                entry["qhG"] += lg_G

        all_data = [
            e
            for e in all_data
            if not (
                e["Subdir"] in folder_to_lg
                and e["Substituent"] == folder_to_lg[e["Subdir"]]
            )
        ]

        return all_data

    def save_structural_summary(
        self, all_data, output_path="structural_summary_data.csv"
    ):
        clean_data = []

        state_order = {cfg.STATE_FOLDERS[s]: i for i, s in enumerate(cfg.ORDER_ENTRY)}
        hammett_folder = cfg.STATE_FOLDERS["Hammett_constants"]
        fragment_folder = cfg.STATE_FOLDERS["fragment"]
        # PhenOH first, then PhenO — swap to match cfg.PHENO_SUFFIXES order if it becomes a problem
        hammett_variant = {
            suffix: i for i, suffix in enumerate(reversed(cfg.PHENO_SUFFIXES))
        }

        def _sort_key(entry):
            subdir = entry["Subdir"]
            name = entry["Name"]
            sub = entry["Substituent"] or ""

            if subdir in state_order:
                return (state_order[subdir], 0, sub, name)

            if subdir == hammett_folder:
                for suffix, v_idx in hammett_variant.items():
                    if name.startswith(suffix + cfg.PREFIX_SEPARATOR):
                        return (100, v_idx, sub, name)
                return (100, 99, sub, name)

            if subdir == fragment_folder:
                return (101, 0, sub, name)

            return (102, 0, sub, name)

        for entry in sorted(all_data, key=_sort_key):
            clean_data.append(
                {
                    "Name": entry["Name"],
                    "Subdir": entry["Subdir"],
                    "Substituent": entry["Substituent"],
                    "Charge": entry["Charge"],
                    "Multiplicity": entry["Multiplicity"],
                    "NumImFreq": entry["NumImFreq"],
                    "Energy (Eh)": (
                        f"{entry['Energy']:.8f}" if entry["Energy"] is not None else ""
                    ),
                    "qhG (Eh)": (
                        f"{entry['qhG']:.8f}" if entry["qhG"] is not None else ""
                    ),
                }
            )

        CsvIO.write_list_to_csv(clean_data, output_path)

    def build_targets_data(self, all_data, output_path="targets.csv"):
        abs_by_sub = {}

        lg_names = set((cfg.LEAVING_GROUP or {}).values())

        for entry in all_data:
            sub = entry["Substituent"]
            if sub in lg_names:
                continue

            state_col = self._raw_state_to_col(entry["Subdir"])

            if sub not in abs_by_sub:
                abs_by_sub[sub] = {}

            abs_by_sub[sub][state_col] = {"E": entry["Energy"], "G": entry["qhG"]}

        expected_state_cols = {cfg.COLUMN_PREFIX[s] for s in cfg.STATES}
        missing_report = {}
        for sub, per_state in abs_by_sub.items():
            for state_col in expected_state_cols - set(per_state.keys()):
                missing_report.setdefault(state_col, []).append(sub)
        if missing_report:
            total = sum(len(subs) for subs in missing_report.values())
            emit.log(
                f"WARNING: targets.csv has {len(missing_report)} state(s) "
                f"with gaps ({total} gap(s) total):"
            )
            for col, subs in sorted(missing_report.items()):
                emit.log(f"  prefix '{col}': {len(subs)} substituent(s) — {subs}")

        column_pairs = []
        for i, ref_sem in enumerate(cfg.STATES):
            ref_col = cfg.COLUMN_PREFIX[ref_sem]
            for state_sem in cfg.STATES[i + 1 :]:
                state_col = cfg.COLUMN_PREFIX[state_sem]
                column_pairs.append((ref_col, state_col))

        rows = []
        for sub in sorted(abs_by_sub.keys()):
            row = {"Substituent": sub}
            for ref_col, state_col in column_pairs:
                if ref_col not in abs_by_sub[sub] or state_col not in abs_by_sub[sub]:
                    continue
                ref_E = abs_by_sub[sub][ref_col].get("E")
                ref_G = abs_by_sub[sub][ref_col].get("G")
                state_E = abs_by_sub[sub][state_col].get("E")
                state_G = abs_by_sub[sub][state_col].get("G")
                if ref_E is not None and state_E is not None:
                    row[f"{ref_col}_E_{state_col}"] = (
                        state_E - ref_E
                    ) * HARTREE_TO_KCAL_PER_MOLE
                if ref_G is not None and state_G is not None:
                    row[f"{ref_col}_G_{state_col}"] = (
                        state_G - ref_G
                    ) * HARTREE_TO_KCAL_PER_MOLE
            rows.append(row)

        targets_df = pd.DataFrame(rows)

        cols = ["Substituent"]
        for mode in ("G", "E"):
            for ref_col, state_col in column_pairs:
                c = f"{ref_col}_{mode}_{state_col}"
                if c in targets_df.columns:
                    cols.append(c)
        targets_df = targets_df[cols]

        for name, fn in cfg.DERIVED_TARGETS.items():
            try:
                targets_df[name] = fn(targets_df)
            except KeyError as e:
                emit.both(f"WARNING: {name} cannot be computed: {e}")

        targets_df = targets_df.sort_values("Substituent").reset_index(drop=True)
        CsvIO.write_dataframe_to_csv(targets_df, output_path)
        return targets_df

    def run_analysis(self, output_dir="."):

        if not self.goodvibes_runner.check_available():
            emit.both(
                "WARNING: GoodVibes not available; qhG targets will be NaN, "
                "E targets still computed from logs."
            )

        all_data = self.extract_all_data()

        self.save_structural_summary(
            all_data, os.path.join(output_dir, "structural_summary_data.csv")
        )
        # add energy of 1 to 2(R) in reagents, and pyridine=leaving group to 4(R)
        all_data = self._apply_leaving_group_correction(all_data)

        targets_df = self.build_targets_data(
            all_data, os.path.join(output_dir, "targets.csv")
        )
        emit.both("\nCreated structural_summary_data.csv and targets.csv")
        return all_data, targets_df


def run(output_dir="."):
    return EnergyProfileAnalyzer().run_analysis(output_dir=output_dir)
