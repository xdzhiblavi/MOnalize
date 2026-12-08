import project_configuration as cfg
import csv
import os
import pandas as pd


class PathUtils:
    """Directory-related functionality"""

    @staticmethod
    def get_dir(dir_name, root_name):
        """Returns absolute path of directory inside root directory"""

        root = PathUtils.find_root_dir(root_name)
        if isinstance(dir_name, str):
            path = os.path.join(root, dir_name)
        else:
            path = os.path.join(root, *dir_name)
        if not os.path.isdir(path):
            raise FileNotFoundError(
                f"Directory '{path}' does not exist. Make sure to call the script from 'data' folder"
            )
        return path

    @staticmethod
    def find_root_dir(root_name):
        """Returns absolute path of root directory. Demands running from 'data' dir."""

        current_dir = os.path.abspath(os.getcwd())
        while True:
            if os.path.basename(current_dir) == root_name:
                return current_dir
            parent_dir = os.path.dirname(current_dir)
            if parent_dir == current_dir:
                raise FileNotFoundError(
                    f"Root directory '{root_name}' not found. Make sure to call the script from 'data' folder"
                )
            current_dir = parent_dir

    @staticmethod
    def extract_substituent_from_filename(filename, subdir):
        base = os.path.basename(filename)
        if base.endswith(cfg.LOG_EXTENSION):
            base = base[: -len(cfg.LOG_EXTENSION)]

        if any(base.endswith(s) for s in cfg.PHENO_SUFFIXES):
            return base.split(cfg.PREFIX_SEPARATOR)[0]

        if subdir and base.startswith(subdir + cfg.PREFIX_SEPARATOR):
            return base[len(subdir) + len(cfg.PREFIX_SEPARATOR) :]

        return base


class CsvIO:
    """Input/Output CSV-file functionality"""

    @staticmethod
    def read_csv_to_list(csv_path):
        with open(csv_path, newline="", encoding="utf-8") as f:
            return list(csv.DictReader(f))

    @staticmethod
    def write_list_to_csv(data, csv_path, fieldnames=None):
        float_fmt = ".4"
        if not data:
            return
        if fieldnames is None:
            fieldnames = list(data[0].keys())
        formatted_data = [
            {
                k: f"{v:{float_fmt}}" if isinstance(v, float) else v
                for k, v in row.items()
            }
            for row in data
        ]
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(formatted_data)

    @staticmethod
    def read_csv_to_dataframe(csv_path):
        return pd.read_csv(csv_path)

    @staticmethod
    def write_dataframe_to_csv(df, csv_path, index=False):
        df.to_csv(csv_path, float_format="%.4g", index=index)

    @staticmethod
    def merge_csvs_on_substituent(csv_paths):
        merged = None
        for path in csv_paths:
            df = pd.read_csv(path)
            if merged is None:
                merged = df
            else:
                merged = merged.merge(df, on="Substituent", how="outer")
        return merged


def extract_final_geometries(dirs, output_path, order_entry):
    """
    Creates SI_structures_trj.xyz with all final Cartesian coordinates from directories Energy_profiles,
    E_HU, Hammett_constants by parsing ORCA files from those directories
    """

    print("\nCreating _trj.xyz file with final structure Cartesian coordinates...\n")

    all_files = []
    for dir_name in dirs:
        base_dir = PathUtils.get_dir(dir_name, "data")
        for root, _, files in os.walk(base_dir):
            for fname in files:
                if fname.endswith(cfg.LOG_EXTENSION):
                    filepath = os.path.join(root, fname)

                    entry_type = None
                    for entry in order_entry:
                        if (
                            fname.startswith(entry + cfg.PREFIX_SEPARATOR)
                            or os.path.basename(root) == entry
                        ):
                            entry_type = entry
                            break

                    substituent = None
                    for entry in order_entry:
                        if fname.startswith(entry + cfg.PREFIX_SEPARATOR):
                            substituent = fname[
                                len(entry)
                                + len(cfg.PREFIX_SEPARATOR) : -len(cfg.LOG_EXTENSION)
                            ]
                            break
                    if substituent is None and cfg.PREFIX_SEPARATOR in fname:
                        substituent = fname.split(cfg.PREFIX_SEPARATOR, 1)[-1][
                            : -len(cfg.LOG_EXTENSION)
                        ]
                    all_files.append(
                        {
                            "filepath": filepath,
                            "fname": fname,
                            "entry_type": entry_type,
                            "substituent": substituent,
                        }
                    )

    ordered_files = []
    used_files = set()
    for entry in order_entry:

        entry_files = [f for f in all_files if f["entry_type"] == entry]
        entry_files.sort(key=lambda x: x["substituent"] or "")
        ordered_files.extend(entry_files)
        used_files.update(f["filepath"] for f in entry_files)

    remaining_files = [f for f in all_files if f["filepath"] not in used_files]
    remaining_files.sort(key=lambda x: (x["substituent"] or "", x["fname"]))
    ordered_files.extend(remaining_files)

    total_files = len(ordered_files)
    processed_files = 0

    with open(output_path, "w", encoding="utf-8") as out_f:
        for fileinfo in ordered_files:
            filepath = fileinfo["filepath"]
            fname = fileinfo["fname"]
            try:
                with open(filepath, "r", encoding="utf-8") as file:
                    lines = file.readlines()
                fe_indices = [
                    i
                    for i, line in enumerate(lines)
                    if "FINAL ENERGY EVALUATION AT THE STATIONARY POINT" in line
                ]
                if not fe_indices:
                    print(
                        f"  No FINAL ENERGY EVALUATION block found in {filepath}. ORCA job is unsuccessful or file corrupted:("
                    )
                    continue
                fe_idx = fe_indices[-1]
                cc_idx = None
                for i in range(fe_idx, min(fe_idx + 100, len(lines))):
                    if "CARTESIAN COORDINATES (ANGSTROEM)" in lines[i]:
                        cc_idx = i
                        break
                if cc_idx is None:
                    print(
                        f"  No ANGSTROEM coordinate block found in {filepath}. ORCA job is unsuccessful or file corrupted:("
                    )
                    continue
                coord_start = cc_idx + 1
                while coord_start < len(lines) and lines[
                    coord_start
                ].strip().startswith("-"):
                    coord_start += 1
                coord_lines = []
                for line in lines[coord_start:]:
                    if (
                        line.strip().startswith("-")
                        or "CARTESIAN COORDINATES" in line
                        or "ATOMIC COORDINATES" in line
                        or "END" in line
                    ):
                        break
                    if line.strip():
                        coord_lines.append(line.rstrip())
                if not coord_lines:
                    print(
                        f"  No coordinates found in {filepath}. ORCA job is unsuccessful or file corrupted:("
                    )
                    continue
                base_name_no_ext = os.path.splitext(fname)[0]
                out_f.write(base_name_no_ext + "\n")
                for cl in coord_lines:
                    out_f.write(cl + "\n")
                out_f.write("\n")
                processed_files += 1
            except Exception as e:
                print(f"  Error processing {filepath}: {e}")

    print(f"\nTotal ORCA files found: {total_files}")
    print(f"Total files successfully processed: {processed_files}")
    print(f"Structures written to {output_path}\n")
