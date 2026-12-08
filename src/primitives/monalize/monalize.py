import os
import numpy as np
import pandas as pd
import project_configuration as cfg
import utils.emit as emit
import primitives.monalize.validate as validate
from utils.utils_general import CsvIO, PathUtils
import utils.utils_monalize as utils
import traceback

if "common_group" not in cfg.CORE_ATOMS:
    raise RuntimeError(
        "project_configuration.CORE_ATOMS must contain a 'common_group' entry."
    )

_missing = [s for s in cfg.SUBSTITUENT_NAMES if s not in cfg.SUBSTITUENT_ATOMS]
if _missing:
    raise RuntimeError(f"SUBSTITUENT_ATOMS missing entries for: {_missing}")

_empty = [s for s, a in cfg.SUBSTITUENT_ATOMS.items() if not a]
if _empty:
    raise RuntimeError(f"SUBSTITUENT_ATOMS has empty atom lists for: {_empty}")

fragment_atom_info = {
    substituent_name: {
        "common_atoms": list(cfg.CORE_ATOMS["common_group"][0]),
        "substituent_atoms": list(substituent_atoms),
    }
    for substituent_name, substituent_atoms in cfg.SUBSTITUENT_ATOMS.items()
}


class MonalizeCalculator:

    @staticmethod
    def get_reference_populations(
        mol, mo_coeff, homo_idx, lumo_idx, S, info, common_basis=None
    ):
        if common_basis is None:
            common_basis = utils.get_basis_indices_from_mol(mol, info["common_atoms"])

        basis_sets = utils.build_basis_sets(mol, info)

        homo_vec = mo_coeff[common_basis, homo_idx]
        lumo_vec = mo_coeff[common_basis, lumo_idx]

        populations = {
            key: {
                "HOMO": utils.compute_population(mo_coeff, basis, homo_idx, S),
                "LUMO": utils.compute_population(mo_coeff, basis, lumo_idx, S),
            }
            for key, basis in basis_sets.items()
        }
        return populations, homo_vec, lumo_vec

    @staticmethod
    def get_target_populations(
        mol,
        mo_coeff,
        homo_idx,
        lumo_idx,
        S,
        info,
        ref_homo_vec,
        ref_lumo_vec,
        sub_name,
        apply_overrides,
        reference_substituent,
        common_basis=None,
    ):
        """!overrides are not applied unless the user has a specific hypothesis beyond the algorithm"""
        if common_basis is None:
            common_basis = utils.get_basis_indices_from_mol(mol, info["common_atoms"])

        basis_sets = utils.build_basis_sets(mol, info)

        w = int(cfg.MONALIZE_CANDIDATE_WINDOW)
        n_mo = mo_coeff.shape[1]

        occ_center_point = homo_idx + int(cfg.REFERENCE_ORBITALS["occ"])
        virt_center_point = lumo_idx + int(cfg.REFERENCE_ORBITALS["virt"])

        occ_start = min(max(occ_center_point, 0), n_mo - 1)
        occ_stop = max(occ_center_point - w - 1, -1)
        occ_candidates = list(range(occ_start, occ_stop, -1))

        virt_start = min(max(virt_center_point, 0), n_mo - 1)
        virt_stop = min(virt_center_point + w + 1, n_mo)
        virt_candidates = list(range(virt_start, virt_stop))

        override = (
            (cfg.MANUAL_ORBITAL_OVERRIDES or {}).get(sub_name)
            if apply_overrides
            else None
        )

        if override and "occ" in override:
            best_occ_idx = homo_idx + int(override["occ"])
            occ_overlap = utils.compute_normalized_overlap(
                mo_coeff, common_basis, ref_homo_vec, best_occ_idx
            )
            scored_occ = [(best_occ_idx, occ_overlap)]
        else:
            best_occ_idx, occ_overlap, scored_occ = utils.select_orbital_by_overlap(
                mo_coeff, common_basis, ref_homo_vec, occ_candidates
            )

        if override and "virt" in override:
            best_virt_idx = lumo_idx + int(override["virt"])
            virt_overlap = utils.compute_normalized_overlap(
                mo_coeff, common_basis, ref_lumo_vec, best_virt_idx
            )
            scored_virt = [(best_virt_idx, virt_overlap)]
        else:
            best_virt_idx, virt_overlap, scored_virt = utils.select_orbital_by_overlap(
                mo_coeff, common_basis, ref_lumo_vec, virt_candidates
            )

        if best_occ_idx is None or best_virt_idx is None:
            emit.log(
                f"!! {sub_name}: no candidate MO has amplitude on shared core "
                f"(occ={best_occ_idx}, virt={best_virt_idx}) — skipping"
            )
            return None, None, None, None, None

        # a good-reference-based orbital selection should be decisive
        thr = cfg.MONALIZE_AMBIGUITY_THRESHOLD
        if len(scored_occ) >= 2 and scored_occ[0][1] - scored_occ[1][1] < thr:
            emit.log(
                f"  [orbital ambiguity] REF: {reference_substituent} CAND: {sub_name} occupied: "
                f"best={scored_occ[0][1]:.3f} (idx {scored_occ[0][0]}), "
                f"second best={scored_occ[1][1]:.3f} (idx {scored_occ[1][0]})"
            )
        if len(scored_virt) >= 2 and scored_virt[0][1] - scored_virt[1][1] < thr:
            emit.log(
                f"  [orbital ambiguity] REF: {reference_substituent} CAND: {sub_name} virtual: "
                f"best={scored_virt[0][1]:.3f} (idx {scored_virt[0][0]}), "
                f"second best={scored_virt[1][1]:.3f} (idx {scored_virt[1][0]})"
            )

        populations = {
            key: {
                "HOMO": utils.compute_population(mo_coeff, basis, best_occ_idx, S),
                "LUMO": utils.compute_population(mo_coeff, basis, best_virt_idx, S),
            }
            for key, basis in basis_sets.items()
        }
        return populations, best_occ_idx, best_virt_idx, occ_overlap, virt_overlap


def analyze_reference(reference_substituent, fch_map, apply_overrides=False):
    """fch_map : {substituent_name: absolute_path_to_fch}"""
    results = []

    ref_fch = fch_map.get(reference_substituent)
    if ref_fch is None:
        raise RuntimeError(
            f"Reference fragment '{reference_substituent}' .fch file not found."
        )
    (
        mol_ref,
        mo_coeff_ref,
        raw_ref_homo_idx,
        raw_ref_lumo_idx,
        S_ref,
        mo_energies_ref,
    ) = utils.load_mo_data(ref_fch)

    ref_homo_idx = raw_ref_homo_idx + int(cfg.REFERENCE_ORBITALS["occ"])
    ref_lumo_idx = raw_ref_lumo_idx + int(cfg.REFERENCE_ORBITALS["virt"])

    n_mo = mo_coeff_ref.shape[1]
    if not (0 <= ref_homo_idx < n_mo):
        raise RuntimeError(
            f"REFERENCE_ORBITALS['occ']={cfg.REFERENCE_ORBITALS['occ']} resolves to "
            f"index {ref_homo_idx}, outside [0, {n_mo}) for '{reference_substituent}'."
        )
    if not (0 <= ref_lumo_idx < n_mo):
        raise RuntimeError(
            f"REFERENCE_ORBITALS['virt']={cfg.REFERENCE_ORBITALS['virt']} resolves to "
            f"index {ref_lumo_idx}, outside [0, {n_mo}) for '{reference_substituent}'."
        )

    validate.MonalizeValidator.check_fragment_coverage(
        mol_ref,
        fragment_atom_info[reference_substituent],
        label=f"reference '{reference_substituent}'",
    )

    ref_common_basis = utils.get_basis_indices_from_mol(
        mol_ref, fragment_atom_info[reference_substituent]["common_atoms"]
    )
    ref_populations, ref_homo_vec, ref_lumo_vec = (
        MonalizeCalculator.get_reference_populations(
            mol_ref,
            mo_coeff_ref,
            ref_homo_idx,
            ref_lumo_idx,
            S_ref,
            fragment_atom_info[reference_substituent],
            common_basis=ref_common_basis,
        )
    )

    validate.MonalizeValidator.check_population_sum(
        ref_populations, label=f"reference '{reference_substituent}'"
    )

    e_ou_ref = (
        mo_energies_ref[ref_lumo_idx] - mo_energies_ref[ref_homo_idx]
    ) * utils.HARTREE_TO_EV

    results.append(
        utils.assemble_reference_result(
            ref_populations,
            reference_substituent,
            ref_homo_idx,
            ref_lumo_idx,
            e_ou=e_ou_ref,
            ref_homo_idx=raw_ref_homo_idx,
            ref_lumo_idx=raw_ref_lumo_idx,
        )
    )

    cumulative_score = 0.0
    # iterating over all reference substituted fragments to mzximize overlap
    # but the preferred TYPE (i.e., HOMO, LUMO) of the reference pair is fixed and user-defined
    for sub_name, fpath in fch_map.items():
        if fpath == ref_fch or sub_name not in fragment_atom_info:
            continue

        info = fragment_atom_info[sub_name]
        mol, mo_coeff, homo_idx, lumo_idx, S, mo_energies = utils.load_mo_data(fpath)

        validate.MonalizeValidator.check_fragment_coverage(
            mol, info, label=f"substituent '{sub_name}'"
        )

        populations, best_occ_idx, best_virt_idx, occ_overlap, virt_overlap = (
            MonalizeCalculator.get_target_populations(
                mol,
                mo_coeff,
                homo_idx,
                lumo_idx,
                S,
                info,
                ref_homo_vec,
                ref_lumo_vec,
                sub_name,
                apply_overrides,
                reference_substituent,
                common_basis=utils.get_basis_indices_from_mol(
                    mol, info["common_atoms"]
                ),
            )
        )

        if populations is None:
            emit.log(f"Skipping {sub_name}: no valid orbitals")
            continue

        validate.MonalizeValidator.check_population_sum(
            populations, label=f"substituent '{sub_name}'"
        )

        occ_label = utils.orbital_label(best_occ_idx, homo_idx, lumo_idx)
        virt_label = utils.orbital_label(best_virt_idx, homo_idx, lumo_idx)
        e_ou = (
            mo_energies[best_virt_idx] - mo_energies[best_occ_idx]
        ) * utils.HARTREE_TO_EV

        if not (apply_overrides and sub_name in cfg.MANUAL_ORBITAL_OVERRIDES):
            cumulative_score += occ_overlap + virt_overlap

        results.append(
            utils.assemble_target_result(
                populations,
                sub_name,
                best_occ_idx,
                best_virt_idx,
                occ_overlap,
                virt_overlap,
                occ_label,
                virt_label,
                e_ou=e_ou,
            )
        )

    return results, cumulative_score


def run(output_dir="."):
    root_dir = PathUtils.find_root_dir(cfg.ROOT_DIR_NAME)
    fragment_root = os.path.join(root_dir, cfg.RAW_DIR, cfg.STATE_FOLDERS["fragment"])
    prefix = cfg.STATE_FOLDERS["fragment"] + cfg.PREFIX_SEPARATOR
    extension = cfg.FCH_EXTENSION

    fch_map = {
        fname[len(prefix) : -len(extension)]: os.path.join(fragment_root, fname)
        for fname in sorted(os.listdir(fragment_root))
        if fname.startswith(prefix) and fname.endswith(extension)
    }

    if not fch_map:
        raise RuntimeError(f"No {prefix}*{extension} files found in {fragment_root}.")

    candidate_refs = [s for s in fch_map if s in fragment_atom_info]
    if not candidate_refs:
        raise RuntimeError("No valid candidate reference substituents found.")

    if cfg.MONALIZE_RUN_ALL_REFERENCES:
        best_ref = None
        best_score = -1.0
        best_results = None
        overlap_by_ref = {}
        detail_rows = []

        total_refs = len(candidate_refs)
        emit.both(f"Iterating over {total_refs} reference substituents...")

        for i, ref in enumerate(candidate_refs, 1):
            try:
                results, score = analyze_reference(ref, fch_map, apply_overrides=False)
            except Exception as e:
                emit.log(f"\nReference {ref} failed: {e}\n{traceback.format_exc()}")
                bar = "#" * i + " " * (total_refs - i)
                print(f"\rProgress: [{bar}] {i}/{total_refs}", end="", flush=True)
                continue

            for r in results:
                sub = r["Substituent"]
                total = r["Occ_overlap_sq"] + r["Virt_overlap_sq"]
                overlap_by_ref.setdefault(sub, {})[ref] = total
                detail_rows.append(
                    {
                        "Substituent": sub,
                        "Reference": ref,
                        "Occ_orbital_label": r["Occ_orbital_label"],
                        "Virt_orbital_label": r["Virt_orbital_label"],
                        "Occ_overlap_sq": r["Occ_overlap_sq"],
                        "Virt_overlap_sq": r["Virt_overlap_sq"],
                        "Total_overlap": total,
                    }
                )

            if score > best_score:
                best_score = score
                best_ref = ref
                best_results = results

            bar = "#" * i + " " * (total_refs - i)
            print(f"\rProgress: [{bar}] {i}/{total_refs}", end="", flush=True)
        print()

        if best_ref is None:
            raise RuntimeError("No reference produced results.")

        emit.both(
            f"\nBest reference: {best_ref} (cumulative overlap score = {best_score:.4f})"
        )

        pivot_rows = []
        for sub in sorted(overlap_by_ref):
            row = {"Substituent": sub}
            for ref in candidate_refs:
                row[ref] = overlap_by_ref[sub].get(ref, np.nan)
            row["Overall"] = np.nanmean(
                [overlap_by_ref[sub].get(ref, np.nan) for ref in candidate_refs]
            )
            pivot_rows.append(row)

        pivot_df = pd.DataFrame(pivot_rows)[
            ["Substituent"] + candidate_refs + ["Overall"]
        ]
        pivot_path = os.path.join(output_dir, "orbital_overlap_scores_by_reference.csv")
        pivot_df.to_csv(pivot_path, index=False)
        emit.both(f"Overlap scores saved to {emit.short(pivot_path)}")

        detail_df = pd.DataFrame(detail_rows)
        detail_path = os.path.join(
            output_dir, "orbital_overlap_details_by_reference.csv"
        )
        detail_df.to_csv(detail_path, index=False)
        emit.both(f"Orbital labels saved to {emit.short(detail_path)}")

        best_results, _ = analyze_reference(
            best_ref, fch_map, apply_overrides=True
        )  # overrides are empty by default

    else:
        if cfg.MONALIZE_SINGLE_REFERENCE not in candidate_refs:
            raise RuntimeError(
                f"Single reference '{cfg.MONALIZE_SINGLE_REFERENCE}' not among available substituents."
            )
        best_ref = cfg.MONALIZE_SINGLE_REFERENCE
        best_results, score = analyze_reference(best_ref, fch_map, apply_overrides=True)
        emit.both(
            f"Using single reference: {best_ref} (cumulative overlap score = {score:.4f})"
        )

    best_results.sort(key=lambda r: r["Substituent"])

    output_path = os.path.join(output_dir, "orbital_density_data.csv")
    CsvIO.write_list_to_csv(best_results, output_path, fieldnames=utils.fieldnames())
    emit.both(f"Results saved to {emit.short(output_path)}")


def main():
    run(".")


if __name__ == "__main__":
    main()
