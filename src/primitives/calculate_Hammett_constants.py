import project_configuration as cfg
import os
import pandas as pd
import math
import utils.emit as emit
from utils.utils_general import PathUtils, CsvIO


class HammettConstants:
    """Computes Hammett Constants (sigma_p-H) and writes intermediate and final data to Hammett_constants_data.csv
    author-note: To be extended to compute other types of Hammett Constants in the future
    """

    ROOT_DIR_NAME = cfg.ROOT_DIR_NAME
    HAMMETT_REL_DIR = os.path.join(cfg.RAW_DIR, cfg.STATE_FOLDERS["Hammett_constants"])
    R = 1.9872036e-3
    T = cfg.GOODVIBES_SETTINGS["temperature"]
    LN10 = math.log(10)

    def __init__(self):
        self.root_dir = PathUtils.find_root_dir(self.ROOT_DIR_NAME)
        self.hammett_dir = os.path.join(self.root_dir, self.HAMMETT_REL_DIR)

    def extract_sub_and_suffix(self, filename):
        base = os.path.basename(filename)
        if base.endswith(cfg.LOG_EXTENSION):
            base = base[: -len(cfg.LOG_EXTENSION)]
        for suffix in cfg.PHENO_SUFFIXES:
            prefix = suffix + cfg.PREFIX_SEPARATOR
            if base.startswith(prefix):
                return base[len(prefix) :], suffix
        return None, None

    def parse_hammett_data(self):
        summary_path = os.path.join(
            self.root_dir, cfg.PROCESSED_DIR, "structural_summary_data.csv"
        )
        if not os.path.exists(summary_path):
            print(
                f"WARNING: {summary_path} not found; Hammett constants cannot be computed."
            )
            return []
        df = pd.read_csv(summary_path)
        hammett_folder = cfg.STATE_FOLDERS["Hammett_constants"]
        df = df[df["Subdir"] == hammett_folder]
        entries = []
        for _, row in df.iterrows():
            filename = str(row["Name"])
            sub, suffix = self.extract_sub_and_suffix(filename)
            if sub is None or suffix is None:
                continue

            def _f(x):
                try:
                    return float(x) if x != "" and pd.notna(x) else None
                except (ValueError, TypeError):
                    return None

            entries.append(
                {
                    "Filename": filename,
                    "Substituent": sub,
                    "Charge": row["Charge"],
                    "Multiplicity": row["Multiplicity"],
                    "NumImFreq": row["NumImFreq"],
                    "Energy": _f(row["Energy (Eh)"]),
                    "qhG": _f(row["qhG (Eh)"]),
                }
            )

        return entries

    def calculate_sigma_p(self, hammett_entries):

        PhenO, PhenOH = cfg.PHENO_SUFFIXES
        qhG_lookup = {}

        for entry in hammett_entries:
            sub, suffix = self.extract_sub_and_suffix(entry["Filename"])
            if sub is not None and suffix is not None and entry["qhG"] is not None:
                qhG_lookup[(sub, suffix)] = entry["qhG"] * 627.5095
        qhG_PhOH = qhG_lookup.get(("H", PhenOH))
        qhG_PhO = qhG_lookup.get(("H", PhenO))

        if qhG_PhOH is None or qhG_PhO is None:
            print(
                "WARNING: PhenOH or PhenO reference data missing; "
                "sigma_p-H will be NaN for all substituents."
            )
            return [{"Substituent": "H", "sigma_p-H": 0.0}]
        sigma_data = []
        all_subs = {
            sub
            for (sub, suffix) in qhG_lookup.keys()
            if sub and suffix in (PhenOH, PhenO)
        }

        for X in sorted(all_subs):
            if X == "H":
                continue
            qhG_XPhOH = qhG_lookup.get((X, PhenOH))
            qhG_XPhO = qhG_lookup.get((X, PhenO))

            if qhG_XPhOH is None or qhG_XPhO is None:
                continue

            numerator = (qhG_XPhOH - qhG_XPhO) - (qhG_PhOH - qhG_PhO)
            denominator = self.R * self.T * self.LN10
            sigma_p_minus = numerator / denominator
            sigma_data.append(
                {
                    "Substituent": X,
                    "sigma_p-H": sigma_p_minus,
                }
            )

        sigma_data.append({"Substituent": "H", "sigma_p-H": 0.0})

        return sigma_data

    def write_hammett_constants_data(self, hammett_entries, sigma_data, output_path):
        sigma_map = {item["Substituent"]: item["sigma_p-H"] for item in sigma_data}
        pheno, phenoh = cfg.PHENO_SUFFIXES
        by_sub = {}
        for entry in hammett_entries:
            sub, suffix = self.extract_sub_and_suffix(entry["Filename"])
            if suffix is None:
                continue
            by_sub.setdefault(sub, {})[suffix] = entry

        rows = []
        for sub in sorted(by_sub.keys()):
            phoh = by_sub[sub].get(phenoh)
            pho = by_sub[sub].get(pheno)
            rows.append(
                {
                    "Substituent": sub,
                    f"{phenoh}_E": (
                        f"{phoh['Energy']:.8f}"
                        if phoh and phoh["Energy"] is not None
                        else ""
                    ),
                    f"{phenoh}_G": (
                        f"{phoh['qhG']:.8f}" if phoh and phoh["qhG"] is not None else ""
                    ),
                    f"{pheno}_E": (
                        f"{pho['Energy']:.8f}"
                        if pho and pho["Energy"] is not None
                        else ""
                    ),
                    f"{pheno}_G": (
                        f"{pho['qhG']:.8f}" if pho and pho["qhG"] is not None else ""
                    ),
                    "sigma_p-H": f"{sigma_map[sub]:.4f}" if sub in sigma_map else "",
                }
            )

        CsvIO.write_list_to_csv(rows, output_path)
        emit.both(f"Created {emit.short(output_path)}")

    def run(self, output_dir="."):
        hammett_entries = self.parse_hammett_data()
        if not hammett_entries:
            raise RuntimeError(
                "Hammett data could not be gathered (summary missing or contains no Hammett rows)."
            )
        sigma_data = self.calculate_sigma_p(hammett_entries)
        self.write_hammett_constants_data(
            hammett_entries,
            sigma_data,
            os.path.join(output_dir, "Hammett_constants_data.csv"),
        )


def run(output_dir="."):
    HammettConstants().run(output_dir=output_dir)


def main():
    hammett = HammettConstants()
    hammett.run()


if __name__ == "__main__":
    main()
