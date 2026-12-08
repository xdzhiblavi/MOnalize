import pandas as pd

"""
Project-specific names, methodology flags, and chemistry-specific classification. 
To reuse the pipeline on a new investigation, edit this file.
See METHODS.md for details
"""

## CONVENTIONS CONFIGURATION ######################################################
ROOT_DIR_NAME = "data" 
RAW_DIR = "raw"
PROCESSED_DIR = "processed"
READY_CSV_DIR = "ready_csv"
STATE_PICS_DIR = "state_pics"  # optional
LOG_EXTENSION = ".log"
PHENO_SUFFIXES = ("PhenO", "PhenOH")  # make the sigma type switchable
# target column names always use "_", this separator is for folder names
PREFIX_SEPARATOR = "_"

STATE_INFO = {
    "REAG": {"folder": "REAG", "prefix": "REAG"},
    "Pa": {"folder": "P1", "prefix": "P1"},
    "Pb": {"folder": "P2", "prefix": "P2"},
    "branching_point": {"folder": "IM", "prefix": "IM"},
    "TSa": {"folder": "TS1", "prefix": "TS1"},
    "TSb": {"folder": "TS2", "prefix": "TS2"},
    "fragment": {"folder": "fragment", "prefix": "frag"},
    "Hammett_constants": {"folder": "Hammett_constants", "prefix": "sigma_p-H"},
}

COLUMN_PREFIX = {**{k: v["prefix"] for k, v in STATE_INFO.items()}}
STATE_FOLDERS = {**{k: v["folder"] for k, v in STATE_INFO.items()}}

# Reaction order in which stationary points appear in plots
ORDER_ENTRY = ["REAG", "Pa", "TSa", "branching_point", "TSb", "Pb"]
# Column-pair ordering for targets
STATES = ["REAG", "Pa", "Pb", "branching_point", "TSa", "TSb"]
STATES_IN_EQUILIBRIUM = ["Pa", "branching_point"]
TS_STATES = ["TSa", "TSb"]

# for addition of the constant(R) energy to all states (pyridine is LG, ylide is unsubstituted)
LEAVING_GROUP = {
    "Pb": "pyridine",
    "REAG": "ylide",
}

GOODVIBES_SETTINGS = {
    "qs": "truhlar",
    "fs": 175,
    "temperature": 298.15,
    "concentration": 1,
    "scale_factor": 1.0,
    "invert_freq": "auto",
}

## SUBSTITUENT CONFIGURATION ######################################################
SUBSTITUENT_FEATURES = {
        "resonance_shift_LUMO": {
        "visual": "color",
        "values": {
            "high": "#510E81",  # kind of categorizes saturated/unsaturated leaving CF3 an outlier (bc of hyperconj)
            "low": "#FFCC00", 
            "unknown": "#888888",
        },
        "default": "unknown",
    },

    "rho_O1_HOMO_like": {
        "visual": "color",
        "values": {
            "high": "#0008FF",  
            "low": "#FF5100",  
            "unknown": "#888888",
        },
        "default": "unknown",
    },

    "Hammett_constants": {
        "visual": "color",
        "values": {
            "high": "#A00000",  # — electron-withdrawing
            "low": "#4EABD9",  # — electron-donating
            "unknown": "#888888",
        },
        "default": "unknown",
    },
        "E_OU": {
        "visual": "color",
        "values": {
            "high": "#0008FF",  # — high E_OU (large fragment gap)
            "low": "#FF5100",  # — low E_OU (small fragment gap)
            "unknown": "#888888",
        },
        "default": "unknown",
    },
}

# classification currently unused, using gradients instead.
SUBSTITUENTS = {
    "4-NO2Ph": {"polarizability": "high", "electronic_character": "acceptor", "label": r"4-$\mathrm{NO_2}$Ph"},
    "4-OMePh": {"polarizability": "high", "electronic_character": "donor"},
    "CCH": {"polarizability": "high", "electronic_character": "acceptor"},
    "CF3": {"polarizability": "low", "electronic_character": "acceptor", "label": r"$\mathrm{CF_3}$"},
    "CHCH2": {"polarizability": "high", "electronic_character": "donor", "label": r"$\mathrm{CHCH_2}$"},
    "CHCHCO2Me": {"polarizability": "high", "electronic_character": "acceptor", "label": r"$\mathrm{CHCHCO_2}$Me"},
    "CHCHNMe2": {"polarizability": "high", "electronic_character": "donor", "label": r"$\mathrm{CHCHNMe_2}$"},
    "CN": {"polarizability": "high", "electronic_character": "acceptor"},
    "CO2Me": {"polarizability": "high", "electronic_character": "acceptor", "label": r"$\mathrm{CO_2}$Me"},
    "F": {"polarizability": "low", "electronic_character": "donor"},
    "H": {"polarizability": "low", "electronic_character": "donor"},
    "Me": {"polarizability": "low", "electronic_character": "donor"},
    "N3": {"polarizability": "high", "electronic_character": "donor", "label": r"$\mathrm{N_3}$"},
    "NMe2": {"polarizability": "low", "electronic_character": "donor", "label": r"$\mathrm{NMe_2}$"},
    "NO2": {"polarizability": "high", "electronic_character": "acceptor", "label": r"$\mathrm{NO_2}$"},
}

SUBSTITUENT_NAMES = list(SUBSTITUENTS)

# def _feature_value(sub_name, feature):
#     spec = SUBSTITUENT_FEATURES[feature]
#     label = SUBSTITUENTS[sub_name].get(feature, spec["default"])
#     return spec["values"][label]

# COLORS  = [_feature_value(s, "polarizability")       for s in SUBSTITUENT_NAMES]
# MARKERS = [_feature_value(s, "electronic_character") for s in SUBSTITUENT_NAMES]


## POTENTIAL ENERGY SURFACE CONFIGURATION ##########################################
PES_SOURCE = {
    "files": ["structural_summary_data.csv", "targets.csv"],
    "primitive_ref": "primitives.energy_profiler.run",
}

PES = {}


def _dGa(df):
    sep = "_"
    pa = COLUMN_PREFIX["Pa"]
    im = COLUMN_PREFIX["branching_point"]
    tsb = COLUMN_PREFIX["TSb"]
    top = sep.join([pa, "G", tsb])
    bottom = sep.join([pa, "G", im])
    if top not in df.columns or bottom not in df.columns:
        return pd.Series([float("nan")] * len(df), index=df.index)
    return df[top] - df[bottom].clip(upper=0)


DERIVED_PES_DEFS = {
    "dGa": {"fn": _dGa, "requires": ["Pa", "branching_point", "TSb"], "ylim": (0, 40)},
}

DERIVED_PES = {
    name: defn
    for name, defn in DERIVED_PES_DEFS.items()
    if set(defn["requires"]).issubset(set(STATES))
}

TARGET_TO_STATES = {}
for i, ref in enumerate(STATES):
    for state in STATES[i + 1 :]:
        for mode in ("G", "E"):
            col = f"{COLUMN_PREFIX[ref]}_{mode}_{COLUMN_PREFIX[state]}"
            PES[col] = {"column_name": col, "source": "targets.csv"}
            TARGET_TO_STATES[col] = (ref, state)
for name, defn in DERIVED_PES.items():
    PES[name] = {"column_name": name, "source": "targets.csv", "formula": defn["fn"]}

TARGET_NAMES = list(PES.keys())
DERIVED_TARGETS = {name: defn["fn"] for name, defn in DERIVED_PES.items()}

_YLIM_BY_PAIR = {
    ("REAG", "Pa"): (-40, 0),
    ("REAG", "Pb"): (-40, 0),
    ("REAG", "branching_point"): (-40, 0),
    ("REAG", "TSa"): (-40, 0),
    ("REAG", "TSb"): (-30, 10),
    ("Pa", "Pb"): (-40, 0),
    ("Pa", "branching_point"): (-20, 20),
    ("Pa", "TSa"): (0, 40),
    ("Pa", "TSb"): (0, 40),
    ("Pb", "branching_point"): (-10, 30),
    ("Pb", "TSa"): (0, 40),
    ("Pb", "TSb"): (10, 50),
    ("branching_point", "TSa"): (0, 40),
    ("branching_point", "TSb"): (0, 40),
    ("TSa", "TSb"): (-20, 0),
}

YLIM_DICT = {
    f"{COLUMN_PREFIX[r]}_G_{COLUMN_PREFIX[s]}": v for (r, s), v in _YLIM_BY_PAIR.items()
}
for _name, _defn in DERIVED_PES.items():
    if _defn.get("ylim") is not None:
        YLIM_DICT[_name] = _defn["ylim"]

## DESCRIPTOR CONFIGURATION #######################################################
_bp = COLUMN_PREFIX["branching_point"]
_frag = COLUMN_PREFIX["fragment"]

DESCRIPTOR_SOURCES = {
    "hammett": {
        "file": "Hammett_constants_data.csv",
        "primitive_ref": "primitives.calculate_Hammett_constants.run",
        "columns": ["sigma_p-H"],
    },
    "fmo_gaps": {
        "file": "orbital_gap_data.csv",
        "primitive_ref": "primitives.calculate_FMO_gaps.run",
        "columns": [
            f"HOMO-1_{_bp}",
            f"HOMO_{_bp}",
            f"LUMO_{_bp}",
            f"LUMO+1_{_bp}",
            "E_HL",
        ],
    },
    # "nbo_charges": {
    #     "file": "NBO_charges.csv",
    #     "primitive_ref": None,
    #     "columns": [
    #         "N-NBO-G", "N-NBO-f",
    #         "O-NBO-G", "O-NBO-f",
    #         "C-NBO-G", "C-NBO-f",
    #     ],
    # },
    # "polarizability": {
    #     "file": "polarizability_data.csv",
    #     "primitive_ref": None,
    #     "columns": ["alpha_iso", "alpha_xx", "alpha_yy", "alpha_zz"],
    # },
    # "geometry": {
    #     "file": "geometry_data.csv",
    #     "primitive_ref": None,
    #     "columns": ["angle"],
    # },
    # "user_defined1": {
    #     "file": "user_defined1.csv",
    #     "primitive_ref": None,
    #     "columns": ["my_descriptor_a", "my_descriptor_b"],
    # },
    # ...
}

CONDITIONAL_SOURCES = {
    "monalize_density": {
        "file": "orbital_density_data.csv",
        "primitive_ref": "primitives.monalize.monalize.run",
        "columns": [
            "E_OU",
            "rho_O1_HOMO_like",
            "rho_O2_HOMO_like",
            "rho_O1_LUMO_like",
            "rho_O2_LUMO_like",
            "rho_N_HOMO_like",
            "rho_N_LUMO_like",
            "rho_C_HOMO_like",
            "rho_C_LUMO_like",
            "rho_methyl_HOMO_like",
            "rho_methyl_LUMO_like",
            "rho_substituent_HOMO_like",
            "rho_substituent_LUMO_like",
        ],
    },
}

_all_descriptor_sources = {**DESCRIPTOR_SOURCES, **CONDITIONAL_SOURCES}
DESCRIPTORS = {}
for _src_name, _spec in _all_descriptor_sources.items():
    for _col in _spec["columns"]:
        DESCRIPTORS[_col] = {"column_name": _col, "source": _spec["file"]}
DESCRIPTOR_NAMES = list(DESCRIPTORS)

## LOGIC GATES CONFIGURATION #######################################################
GATE_TARGETS = []

GATE_THRESHOLDS = {
    "resolved": 0.5,
    "partial": 0.3,
    "signature_jump": 0.2,
    "signature_sanity": 0.35,
    "signature_independence": 0.2,
    "collinear_r": 0.7,
}

COMPOSITE_DESCRIPTORS = {
        "resonance_shift_LUMO": {
        "rho_C_LUMO_like": 1.0,
        "rho_N_LUMO_like": -1.0,
    },
        "resonance_shift_HOMO": {
        "rho_C_HOMO_like": 1.0,
        "rho_N_HOMO_like": -1.0,
    },
        "resonance_shift": {
        "rho_C_LUMO_like": 1.0,
        "rho_N_HOMO_like": -1.0,
    },
        "total_O_LUMO": {
        "rho_O1_LUMO_like": 1.0,
        "rho_O2_LUMO_like": +1.0,
    },
        "total_O_HOMO": {
        "rho_O1_HOMO_like": 1.0,
        "rho_O2_HOMO_like": +1.0,
    },
}

GATE_STAGES = [
    {
        "name": "classical",
        "d1": "sigma_p-H",
        "d2_candidates": ["E_HL"],
        "description": "classical descriptors, sigma base",
    },
   {
        "name": "MOnalize",
        "d1_candidates": [
            "sigma_p-H",
            "E_HL",
            "E_OU",
            "resonance_shift",
            "resonance_shift_LUMO",
            "resonance_shift_HOMO",
            "rho_O1_HOMO_like",
            "rho_O1_LUMO_like",
            "rho_O2_LUMO_like",
            "rho_N_LUMO_like",
            "rho_C_HOMO_like",
            "rho_C_LUMO_like",
            "rho_methyl_HOMO_like",
            "rho_methyl_LUMO_like",
            "rho_substituent_HOMO_like",
            "rho_substituent_LUMO_like",
        ],
        "description": "free search over MO descriptors",
    },
]



GATE_DEFAULT_DESCRIPTOR = "sigma_p-H"
GATE_ALTERNATE_DESCRIPTORS = "E_HL"
SIMPLE_DESCRIPTORS = ["sigma_p-H", "E_HL"]
GATE_CLASS_FEATURES = ("electronic_character", "polarizability")
GATE_N_BOOTSTRAP = 1000
GATE_BOOTSTRAP_SEED = 42
GATE_MANUAL_OVERRIDES = []


## MONALISIS CONFIGURATION #########################################################

# MO files are .fch (for MOKIT). Convert from .gbw or .molden:
# from .gbw:      orca_2mkl fragment_X -mkl ; mkl2fch fragment_X.mkl
# from .molden:   molden2fch fragment_X.molden
FCH_EXTENSION = ".fch"

# "common_group" must cover all core (non-substituent) atoms.
# manually extracted idx of atoms in common_group
# (fragment or branching_point itself if the reacting system is simple).
# Here provided for the nitronate from fragment_R.log files
CORE_ATOMS = {
    "common_group": [[2, 3, 1, 0, 4, 5, 6, 7], "nitronate"],
    "group_1": [[2], "O1"],
    "group_2": [[3], "O2"],
    "group_3": [[1], "N"],
    "group_4": [[0], "C"],
    "group_5": [[4, 5, 6, 7], "methyl"],
}

MONALIZE_RUN_ALL_REFERENCES = (
    True  # iterates over all R's to maximize cumulative overlap
)
MONALIZE_SINGLE_REFERENCE = "H"  # watch for orbital-selection ambiguity in run.log
MONALIZE_AMBIGUITY_THRESHOLD = 0.05

# manually extracted idx of atoms of the substituents (only one R is allowed for now)
# Here provided for the nitronate from fragment_R.log files
SUBSTITUENT_ATOMS = {
    "4-NO2Ph": [8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20],
    "4-OMePh": [8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22],
    "CCH": [8, 9, 10],
    "CF3": [8, 9, 10, 11],
    "CHCH2": [8, 9, 10, 11, 12],
    "CHCHCO2Me": [8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18],
    "CHCHNMe2": [8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20],
    "CN": [8, 9],
    "CO2Me": [8, 9, 10, 11, 12, 13, 14],
    "F": [8],
    "H": [8],
    "Me": [8, 9, 10, 11],
    "N3": [8, 9, 10],
    "NMe2": [8, 9, 10, 11, 12, 13, 14, 15, 16],
    "NO2": [8, 9, 10],
}

# to test hypotheses beyond this algorithm
# define orbital pairs manually to override overlap-based orbital selection
MANUAL_ORBITAL_OVERRIDES = {
    # "N3" : {"occ": 0, "virt" : 0},
    # "4-NO2Ph" : {"occ": 0, "virt" : 0},
    # "F" : {"occ": -1}, #allows partial overriding
}

# please review the [orbital ambiguity] section in run.log
# to verify stability of the chosen reference pair.
# Best reference yielding too many ambiguities may require
# changing the reference orbital pair below
# or visually inspecting the orbitals.

REFERENCE_ORBITALS = {"occ": 0, "virt": 0}  # HOMO-n  # LUMO+n

MONALIZE_CANDIDATE_WINDOW = 10  # spans (REF_OMO-w - REF_UMO+w)

######################################################################################
