import os
import re
import numpy as np
import pandas as pd
import utils.emit as emit
import project_configuration as cfg
from utils.utils_general import PathUtils, CsvIO


def get_last_orbital_energies(filepath):

    try:
        with open(filepath, "r") as f:
            lines = f.readlines()
    except Exception:
        return None

    starts = [i for i, line in enumerate(lines) if line.strip() == "ORBITAL ENERGIES"]
    if not starts:
        return None

    start = starts[-1]

    orbitals = {}
    parsed_any = False

    for line in lines[start + 1 :]:
        s = line.strip()
        if not s or s.startswith("----") or s.startswith("===="):
            continue
        if (
            "Alpha spin orbitals" in s or "BETA SPIN" in s
        ):  # DOES NOT SUPPORT OPEN SHELL ANYWHeRE
            break

        parts = s.split()
        if len(parts) < 4:
            if parsed_any:
                break
            else:
                continue

        try:
            idx = int(parts[0])
            occ = float(parts[1])
            e_ev = float(parts[3])
            orbitals[idx] = (occ, e_ev)
            parsed_any = True
        except (ValueError, IndexError):
            if parsed_any:
                break
            else:
                continue

    return orbitals if orbitals else None


def find_homo_lumo(orbitals):
    occupied = [idx for idx, (occ, _) in orbitals.items() if occ > 0.0]
    virtual = [idx for idx, (occ, _) in orbitals.items() if occ == 0.0]
    if not occupied or not virtual:
        return None, None
    return max(occupied), min(virtual)


def extract_frontier_info(filepath):
    orbitals = get_last_orbital_energies(filepath)
    if orbitals is None:
        return None

    homo, lumo = find_homo_lumo(orbitals)
    if homo is None or lumo is None:
        return None

    idx_homo_m1 = homo - 1
    idx_homo = homo
    idx_lumo = lumo
    idx_lumo_p1 = lumo + 1

    e_homo_m1 = orbitals.get(idx_homo_m1, (None, None))[1]
    e_homo = orbitals.get(idx_homo, (None, None))[1]
    e_lumo = orbitals.get(idx_lumo, (None, None))[1]
    e_lumo_p1 = orbitals.get(idx_lumo_p1, (None, None))[1]

    if e_homo is None or e_lumo is None:
        return None

    return (
        idx_homo_m1,
        idx_homo,
        idx_lumo,
        idx_lumo_p1,
        e_homo_m1,
        e_homo,
        e_lumo,
        e_lumo_p1,
    )


def extract_detailed_frontier_info(filepath):
    orbitals = get_last_orbital_energies(filepath)
    if orbitals is None:
        return None

    homo, lumo = find_homo_lumo(orbitals)
    if homo is None or lumo is None:
        return None

    labels = [
        "HOMO-3",
        "HOMO-2",
        "HOMO-1",
        "HOMO",
        "LUMO",
        "LUMO+1",
        "LUMO+2",
        "LUMO+3",
    ]
    offsets = [-3, -2, -1, 0, 0, 1, 2, 3]

    idx_list = []
    energy_list = []

    for label, offset in zip(labels, offsets):
        if label.startswith("HOMO"):
            idx = homo + offset
        else:
            idx = lumo + offset
        idx_list.append(idx)
        energy = orbitals.get(idx, (None, None))[1]
        energy_list.append(energy)

    if energy_list[3] is None or energy_list[4] is None:
        return None

    return tuple(idx_list + energy_list)


def extract_substituent(filepath, state):
    fname = os.path.basename(filepath)
    return PathUtils.extract_substituent_from_filename(fname, state)


def process_directory(dir_path, state):
    results = {}
    detailed_results = {}

    if not os.path.isdir(dir_path):
        emit.both(f"Directory '{emit.short(dir_path)}' not found. skipping.")
        return results, detailed_results

    for root, _, files in os.walk(dir_path):
        for fname in files:
            if not fname.endswith(cfg.LOG_EXTENSION):
                continue

            filepath = os.path.join(root, fname)
            sub = extract_substituent(filepath, state)
            if not sub:
                continue

            info = extract_frontier_info(filepath)
            if info is None:
                emit.log(f"Warning: missing HOMO/LUMO for {filepath}")
                continue

            (
                idx_homo_m1,
                idx_homo,
                idx_lumo,
                idx_lumo_p1,
                e_homo_m1,
                e_homo,
                e_lumo,
                e_lumo_p1,
            ) = info

            results[sub] = {
                "HOMO-1_idx": idx_homo_m1,
                "HOMO_idx": idx_homo,
                "LUMO_idx": idx_lumo,
                "LUMO+1_idx": idx_lumo_p1,
                "HOMO-1": e_homo_m1,
                "HOMO": e_homo,
                "LUMO": e_lumo,
                "LUMO+1": e_lumo_p1,
            }

            detail_info = extract_detailed_frontier_info(filepath)
            if detail_info is not None:
                idx_list = detail_info[:8]
                energy_list = detail_info[8:]
                labels = [
                    "HOMO-3",
                    "HOMO-2",
                    "HOMO-1",
                    "HOMO",
                    "LUMO",
                    "LUMO+1",
                    "LUMO+2",
                    "LUMO+3",
                ]
                detail_entry = {}
                for i, label in enumerate(labels):
                    detail_entry[f"{label}_idx"] = idx_list[i]
                    detail_entry[label] = energy_list[i]
                detailed_results[sub] = detail_entry

    return results, detailed_results


def build_orbital_gap_data(im_data, output_path="orbital_gap_data.csv"):

    bp_suffix = cfg.COLUMN_PREFIX["branching_point"]
    all_subs = sorted(im_data.keys())
    rows = []

    for sub in all_subs:
        im = im_data.get(sub, {})
        homo_im = im.get("HOMO")
        lumo_im = im.get("LUMO")

        e_hl = (
            (lumo_im - homo_im)
            if (homo_im is not None and lumo_im is not None)
            else None
        )

        homo1 = im.get("HOMO-1")
        lumo1 = im.get("LUMO+1")

        rows.append(
            {
                "Substituent": sub,
                f"HOMO-1_idx_{bp_suffix}": im.get("HOMO-1_idx"),
                f"HOMO_idx_{bp_suffix}": im.get("HOMO_idx"),
                f"LUMO_idx_{bp_suffix}": im.get("LUMO_idx"),
                f"LUMO+1_idx_{bp_suffix}": im.get("LUMO+1_idx"),
                f"HOMO-1_{bp_suffix}": homo1,
                f"HOMO_{bp_suffix}": homo_im,
                f"LUMO_{bp_suffix}": lumo_im,
                f"LUMO+1_{bp_suffix}": lumo1,
                "E_HL": e_hl,
            }
        )

    desired_order = [
        "Substituent",
        f"HOMO-1_idx_{bp_suffix}",
        f"HOMO_idx_{bp_suffix}",
        f"LUMO_idx_{bp_suffix}",
        f"LUMO+1_idx_{bp_suffix}",
        f"HOMO-1_{bp_suffix}",
        f"HOMO_{bp_suffix}",
        f"LUMO_{bp_suffix}",
        f"LUMO+1_{bp_suffix}",
        "E_HL",
    ]
    df = pd.DataFrame(rows)
    df = df[[c for c in desired_order if c in df.columns]]
    df = df.sort_values("Substituent").reset_index(drop=True)

    CsvIO.write_dataframe_to_csv(df, output_path)
    emit.both(f"Created {emit.short(output_path)}")
    return df


def build_detailed_orbital_data(
    im_detailed, output_path="orbital_gap_data_detailed.csv"
):

    bp_suffix = cfg.COLUMN_PREFIX["branching_point"]
    all_subs = set(im_detailed.keys())
    rows = []

    labels = [
        "HOMO-3",
        "HOMO-2",
        "HOMO-1",
        "HOMO",
        "LUMO",
        "LUMO+1",
        "LUMO+2",
        "LUMO+3",
    ]

    for sub in all_subs:
        im = im_detailed.get(sub, {})
        row = {"Substituent": sub}
        for label in labels:
            row[f"{label}_idx_{bp_suffix}"] = im.get(f"{label}_idx")
            row[f"{label}_{bp_suffix}"] = im.get(label)
        rows.append(row)

    desired_order = ["Substituent"]
    for label in labels:
        desired_order.append(f"{label}_idx_{bp_suffix}")
    for label in labels:
        desired_order.append(f"{label}_{bp_suffix}")

    df = pd.DataFrame(rows)
    df = df[[c for c in desired_order if c in df.columns]]
    df = df.sort_values("Substituent").reset_index(drop=True)

    CsvIO.write_dataframe_to_csv(df, output_path)
    emit.both(f"Created {emit.short(output_path)}")
    return df


def run(output_dir="."):

    root_dir = PathUtils.find_root_dir(cfg.ROOT_DIR_NAME)
    raw_dir = os.path.join(root_dir, cfg.RAW_DIR)

    im_dir = os.path.join(raw_dir, cfg.STATE_FOLDERS["branching_point"])
    im_data, im_detailed = process_directory(
        im_dir, cfg.STATE_FOLDERS["branching_point"]
    )

    output_path = os.path.join(output_dir, "orbital_gap_data.csv")
    build_orbital_gap_data(im_data, output_path)

    detailed_path = os.path.join(output_dir, "orbital_gap_data_detailed.csv")
    build_detailed_orbital_data(im_detailed, detailed_path)


def main():
    run(".")


if __name__ == "__main__":
    main()
