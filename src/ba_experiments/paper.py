"""Settings of the paper's PPMI experiments, kept in one place."""

# Pairwise registration (native space, healthy controls): Figure 10 and
# Tables A.4, A.5 and A.22.
REGISTRATION_TRACTS = ["AF_L", "AF_R", "CCMid", "CC_ForcepsMajor",
                       "CC_ForcepsMinor", "CST_L", "CST_R", "ILF_L", "ILF_R"]
REGISTRATION = {
    "group": "control",
    "space": "org_bundles",
    "methods": ["slr", "hslr"],
    # The paper used 400 random pairs per tract (--n-pairs 400, about 300
    # CPU-hours). 50 pairs keep the run to a few hours on a workstation; the
    # first 50 of the paper's pairs are used, so it is a subset of the paper.
    "n_pairs": 50,
    "n_stream": 400,
    "n_point": 20,
    "x0": "affine",
    "pair_seed": 666,
    "stream_seed": 656,
}

# Figure 4: HSLR convergence. As in the paper, the two bundles are the same
# tract of one subject in its native space (org_bundles, bundle 1) and in MNI
# space (rec_bundles, bundle 2); both are centred, then registered with HSLR
# ten times in a row. The paper shows AF_L, CST_L, CCMid and ML_L.
CONVERGENCE = {
    "group": "control",
    "subject": "3805",
    "tracts": ["AF_L"],
    "n_stream": 500,
    "n_point": 20,
    "seed": 10,
    "n_iter": 10,
    "stages": [0, 2, 4, 8, 10],
    "x0": "affine",
}
VIEW = {"AF_L": "left", "AF_R": "right", "CST_L": "anterior",
        "CST_R": "anterior", "CCMid": "anterior", "ML_L": "anterior",
        "ML_R": "anterior", "ILF_L": "left", "ILF_R": "right",
        "CC_ForcepsMajor": "superior", "CC_ForcepsMinor": "superior"}

# Figure 9: repeated registration of one pair of bundles (two healthy
# controls, MNI space), alternating which bundle is moved.
REPEATED = {
    "group": "control",
    "subjects": ["3805", "3806"],
    "space": "rec_bundles",
    "tracts": ["AF_R", "AF_L", "CCMid"],
    "methods": ["slr", "hslr", "bundlewarp"],
    "n_stream": 200,
    "n_point": 20,
    "seed": 10,
    "n_iter": 10,
    "x0": "affine",
}

# Atlas construction (MNI space, healthy controls: BA-PPMI-HC).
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

# Atlas validation (every subject's bundle scored against each atlas):
# Tables 1, 2, A.2 and A.3.
VALIDATION = {
    "space": "rec_bundles",
    "n_stream": 2000,
    "n_point": 20,
    "min_streamlines": 10,
    "seed": 656,
    "measures": ["ba", "bmd", "jaccard", "overreach"],
}

# --quick: a run of minutes instead of hours, to check an installation.
QUICK_TRACTS = ["AF_L", "CST_L"]
QUICK = {"n_pairs": 20, "n_stream": 200, "n_stream_max": 500,
         "max_subjects": 8}

DISPLAY_NAME = {"CC_ForcepsMajor": "CC_Fmaj", "CC_ForcepsMinor": "CC_Fmin"}
METHOD_LABEL = {"slr": "SLR", "hslr": "HSLR", "bundlewarp": "BW"}
METHOD_COLOR = {"slr": "#d1495b", "hslr": "#2a7de1", "bundlewarp": "#2e8b57"}
