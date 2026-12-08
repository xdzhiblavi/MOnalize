import os
import os
import shutil
import subprocess
import uuid
import numpy as np
import functools
import project_configuration as cfg
from mokit.lib.gaussian import mo_fch2py
from mokit.lib.rwwfn import read_nbf_and_nif_from_fch

HARTREE_TO_EV = 27.21139


def _assemble_population_fields(populations):
    fields = {}
    for key, pops in populations.items():
        label = "substituent" if key == "substituent" else cfg.CORE_ATOMS[key][1]
        homo = pops["HOMO"]
        lumo = pops["LUMO"]

        fields[f"rho_{label}_HOMO_like"] = homo
        fields[f"rho_{label}_LUMO_like"] = lumo
        fields[f"Delta_rho_{label}"] = lumo - homo
    return fields


def assemble_reference_result(
    populations,
    reference_substituent,
    homo_idx,
    lumo_idx,
    e_ou=None,
    ref_homo_idx=None,
    ref_lumo_idx=None,
):
    ref_homo_idx = homo_idx if ref_homo_idx is None else ref_homo_idx
    ref_lumo_idx = lumo_idx if ref_lumo_idx is None else ref_lumo_idx
    return {
        "Substituent": reference_substituent,
        "Occupied_orbital_idx": homo_idx,
        "Virtual_orbital_idx": lumo_idx,
        "Occ_orbital_label": orbital_label(homo_idx, ref_homo_idx, ref_lumo_idx),
        "Virt_orbital_label": orbital_label(lumo_idx, ref_homo_idx, ref_lumo_idx),
        "Occ_overlap_sq": 1.0,
        "Virt_overlap_sq": 1.0,
        **_assemble_population_fields(populations),
        "E_OU": e_ou,
    }


def assemble_target_result(
    populations,
    sub_name,
    occ_idx,
    virt_idx,
    occ_overlap,
    virt_overlap,
    occ_label,
    virt_label,
    e_ou=None,
):
    return {
        "Substituent": sub_name,
        "Occupied_orbital_idx": occ_idx,
        "Virtual_orbital_idx": virt_idx,
        "Occ_orbital_label": occ_label,
        "Virt_orbital_label": virt_label,
        "Occ_overlap_sq": occ_overlap,
        "Virt_overlap_sq": virt_overlap,
        **_assemble_population_fields(populations),
        "E_OU": e_ou,
    }


def fieldnames():
    dummy_populations = {
        key: {"HOMO": 0.0, "LUMO": 0.0}
        for key in list(cfg.CORE_ATOMS.keys()) + ["substituent"]
    }
    dummy = assemble_target_result(
        populations=dummy_populations,
        sub_name="",
        occ_idx=0,
        virt_idx=1,
        occ_overlap=0.0,
        virt_overlap=0.0,
        occ_label="",
        virt_label="",
        e_ou=0.0,
    )
    return list(dummy.keys())


def get_basis_indices_from_mol(mol, atom_list) -> list:
    # turns atom idx corresponding to atom group into basis idx list
    slices = mol.aoslice_by_atom()
    indices = []
    for atom_idx in atom_list:
        start = int(slices[atom_idx, 2])
        stop = int(slices[atom_idx, 3])
        indices.extend(range(start, stop))
    return indices


def build_basis_sets(mol, info):
    # labels (i.e., O1) are relevant for CSV reporting only
    basis_sets = {}
    for group_key, (atoms, _label) in cfg.CORE_ATOMS.items():
        basis_sets[group_key] = get_basis_indices_from_mol(mol, atoms)
    basis_sets["substituent"] = get_basis_indices_from_mol(
        mol, info["substituent_atoms"]
    )
    return basis_sets


def compute_population(mo_coeff, basis_indices, mo_idx, S):
    # Mulliken gross population of orbital mo_idx on the given basis-function subset
    if not basis_indices:
        return None
    c = mo_coeff[:, mo_idx]
    Sc = S @ c
    return float(np.sum(c[basis_indices] * Sc[basis_indices]))


def compute_normalized_overlap(mo_coeff, common_basis_indices, ref_vec, idx):
    # basis-depedent, but tolerant to different geometry (true QM spatial overlap is not)
    # overlap(cand) = (c_cand · c_ref)² / (|c_cand|² |c_ref|²) = cos^2(angle between two AO-coefficient vectors)
    candidate_vec = mo_coeff[common_basis_indices, idx]
    cand_norm = np.dot(candidate_vec, candidate_vec)
    ref_norm = np.dot(ref_vec, ref_vec)
    if cand_norm == 0 or ref_norm == 0:
        return 0.0
    dot = np.dot(candidate_vec, ref_vec)
    return (dot * dot) / (cand_norm * ref_norm)


def select_orbital_by_overlap(
    mo_coeff, common_basis_indices, ref_vec, candidate_indices
):
    # returns best idx, best score and all scores
    if np.dot(ref_vec, ref_vec) == 0.0:
        return None, 0.0, []
    scored = [
        (idx, score)
        for idx in candidate_indices
        if (
            score := compute_normalized_overlap(
                mo_coeff, common_basis_indices, ref_vec, idx
            )
        )
        > 0.0
    ]
    if not scored:
        return None, 0.0, []

    scored.sort(key=lambda t: -t[1])
    return scored[0][0], scored[0][1], scored


def orbital_label(index, homo_idx, lumo_idx):
    if index == homo_idx:
        return "HOMO"
    elif index < homo_idx:
        return f"HOMO-{homo_idx - index}"
    elif index == lumo_idx:
        return "LUMO"
    else:
        return f"LUMO+{index - lumo_idx}"


def resolve_orbital(label, homo_idx, lumo_idx):
    if isinstance(label, int):
        return label
    if label == "HOMO":
        return homo_idx
    if label == "LUMO":
        return lumo_idx
    if label.startswith("HOMO-"):
        return homo_idx - int(label[5:])
    if label.startswith("LUMO+"):
        return lumo_idx + int(label[5:])
    raise ValueError(f"Unknown orbital label: {label}")


def _read_mo_energy_from_fch(fch_path, nif):

    with open(fch_path) as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        if line.strip().lower().startswith("alpha orbital energies"):
            values = []
            for l in lines[i + 1 :]:
                s = l.strip()
                if not s:
                    continue
                # section headers are non-numeric
                try:
                    values.extend(float(x) for x in s.split())
                except ValueError:
                    break
                if len(values) >= nif:
                    break
            return np.array(values[:nif])

    raise RuntimeError(f"'Alpha Orbital Energies' not found in {fch_path}")


def _direct_load_mol_from_fch(fch_path):
    # runs bas_fch2py directly and exec() the generated Python code in an isolated namespace
    tag = f"tmp_mokit_{uuid.uuid4().hex}"
    tmp_fch = f"{tag}.fch"
    tmp_py = f"{tag}.py"
    try:
        shutil.copyfile(fch_path, tmp_fch)
        subprocess.run(
            ["bas_fch2py", tmp_fch, "-obj"], check=True, stdout=subprocess.DEVNULL
        )
        with open(tmp_py, "r") as f:
            code = f.read()
        namespace = {}
        exec(code, namespace)
        return namespace["mol"]
    finally:
        for p in (tmp_fch, tmp_py):
            if os.path.exists(p):
                os.remove(p)


@functools.lru_cache(maxsize=None)
def load_mo_data(fch_path):
    # mol = load_mol_from_fch(fch_path) :( batch-processing issue in MOKIT.
    # used caching to decrease probability of collisions, but _direct_load_mol_from_fcg prevents it entirely

    mo_coeff = mo_fch2py(fch_path)
    nbf, nif = read_nbf_and_nif_from_fch(fch_path)
    mo_energies = _read_mo_energy_from_fch(fch_path, nif)

    if mo_coeff.shape != (nbf, nif):
        raise RuntimeError(
            f"{fch_path}: mo_coeff shape {mo_coeff.shape} != ({nbf}, {nif})"
        )

    mol = _direct_load_mol_from_fch(fch_path)

    if mol.nao != nbf:
        raise RuntimeError(
            f"{fch_path}: load_mol_from_fch returned stale mol (nao={mol.nao} != nbf={nbf})"
        )

    S = mol.intor("int1e_ovlp")

    # MOs from MOkit are already be S-orthonormal (c^T S c = 1 should hold). if not, MOkit failed
    norms = np.einsum("ij,ij->j", mo_coeff, S @ mo_coeff)
    if not np.allclose(norms, 1.0, atol=1e-4):
        worst = float(np.max(np.abs(norms - 1.0)))
        raise RuntimeError(
            f"{fch_path}: MOs not S-orthonormal under MOKIT basis (max |1 - c^T S c| = {worst:.2e})."
            f"Probably a MOKIT conversion issue"
        )

    nelec = mol.nelectron
    if nelec % 2 != 0:
        raise RuntimeError(
            f"{fch_path}: odd electron count ({nelec}) — this pipeline assumes closed-shell"
        )
    homo_idx = nelec // 2 - 1
    lumo_idx = homo_idx + 1

    if homo_idx < 0 or lumo_idx >= nif:
        raise RuntimeError(
            f"{fch_path}: cannot determine HOMO/LUMO (nelec={nelec}, nif={nif})."
        )

    return mol, mo_coeff, homo_idx, lumo_idx, S, mo_energies
