"""Settings of the paper's PPMI experiments, kept in one place."""

# Pairwise registration (native space, healthy controls).
REGISTRATION_TRACTS = ["AF_L", "AF_R", "CCMid", "CC_ForcepsMajor",
                       "CC_ForcepsMinor", "CST_L", "CST_R", "ILF_L", "ILF_R"]
REGISTRATION = {
    "group": "control",
    "space": "org_bundles",
    "methods": ["slr", "hslr"],
    "n_pairs": 400,
    "n_stream": 400,
    "n_point": 20,
    "x0": "affine",
    "pair_seed": 666,
    "stream_seed": 656,
}

# Atlas construction (MNI space, one atlas per group).
ATLAS_TRACTS = ["AF_L", "AF_R", "CST_L", "CST_R", "ILF_L", "ILF_R"]
ATLAS = {
    "space": "rec_bundles",
    "reg_method": "hslr",
    "n_stream_min": 10,
    "n_stream_max": 2000,
    "n_point": 20,
    "x0": "affine",
    "distance": "mdf",
    "comb_method": "rlap",
    "d_max": 300,
    "qbx_thr": 4,
}

# Atlas validation (every subject's bundle scored against each atlas).
VALIDATION = {
    "space": "rec_bundles",
    "n_stream": 2000,
    "n_point": 20,
    "min_streamlines": 10,
    "seed": 656,
    "measures": ["ba", "bmd", "bmd_norm", "jaccard", "dice", "overlap",
                 "overreach"],
}

# --quick: a run of minutes instead of hours, to check an installation.
QUICK_TRACTS = ["AF_L", "CST_L"]
QUICK = {"n_pairs": 20, "n_stream": 200, "n_stream_max": 500,
         "max_subjects": 8}

DISPLAY_NAME = {"CC_ForcepsMajor": "CC_Fmaj", "CC_ForcepsMinor": "CC_Fmin"}
METHOD_LABEL = {"slr": "SLR", "hslr": "HSLR", "bundlewarp": "BW"}
