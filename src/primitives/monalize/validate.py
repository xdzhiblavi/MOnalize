import os
import numpy as np
import utils.emit as emit

POPULATION_RESIDUAL_TOLERANCE = 1e-3


def _disjoint_sum(populations, orb_key):
    return populations["common_group"][orb_key] + populations["substituent"][orb_key]


class MonalizeValidator:

    # preflight check to ensure no loose atoms and no inter-group overlap in config
    # throws runtime error and logs issues for the user to resolve
    @staticmethod
    def check_fragment_coverage(mol, info, label=""):
        combined = list(info["common_atoms"]) + list(info["substituent_atoms"])
        all_atoms = set(range(mol.natm))
        covered = set(combined)

        missing = sorted(all_atoms - covered)
        duplicates = sorted(a for a in covered if combined.count(a) > 1)
        out_of_range = sorted(covered - all_atoms)

        errors = []
        if missing:
            errors.append(f"atoms not covered: {missing}")
        if duplicates:
            errors.append(f"atoms duplicated/overlapping: {duplicates}")
        if out_of_range:
            errors.append(
                f"atom indices out of range (0..{mol.natm - 1}): {out_of_range}"
            )

        if errors:
            prefix = f" ({label})" if label else ""
            raise RuntimeError(
                f"PROBLEM WITH project_configuration.py FILE!! Fragment coverage "
                f"check failed{prefix}: {'; '.join(errors)}."
            )

    # sanity check, not necessary with MOKIT used instead of the older normalization-patch
    # total (un)population must equal 1.0 per orbital (both homo and lumo)
    @staticmethod
    def check_population_sum(populations, label=""):
        homo_sum = _disjoint_sum(populations, "HOMO")
        lumo_sum = _disjoint_sum(populations, "LUMO")
        delta = lumo_sum - homo_sum
        if abs(homo_sum - 1.0) > POPULATION_RESIDUAL_TOLERANCE:
            emit.log(f"!! {label}: HOMO sum = {homo_sum:.6f}, expected 1.0")
        if abs(lumo_sum - 1.0) > POPULATION_RESIDUAL_TOLERANCE:
            emit.log(f"!! {label}: LUMO sum = {lumo_sum:.6f}, expected 1.0")
        if abs(delta) > POPULATION_RESIDUAL_TOLERANCE:
            emit.log(f"!! {label}: delta = {delta:.6f}, expected 0.0")
        return homo_sum, lumo_sum
