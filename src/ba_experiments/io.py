"""Locating and loading bundles.

Every cohort is expected in the layout of the public PPMI derivatives::

    <data_root>/<group>/<subject>/<space>/<file>

where ``<space>`` is ``rec_bundles`` (bundles in the common MNI ICBM-2009a
space) or ``org_bundles`` (the same bundles in each subject's native space).
Other cohorts can be used as they are, as long as they follow this layout.
"""

import os

from dipy.io.streamline import load_tractogram
from dipy.tracking.streamline import (
    relist_streamlines,
    select_random_set_of_streamlines,
    set_number_of_points,
    unlist_streamlines,
)

# The 30 tracts extracted by RecoBundles in the PPMI derivatives.
ALL_TRACTS = [
    "AF_L", "AF_R", "CCMid", "CC_ForcepsMajor", "CC_ForcepsMinor",
    "CST_L", "CST_R", "EMC_L", "EMC_R", "FPT_L", "FPT_R",
    "IFOF_L", "IFOF_R", "ILF_L", "ILF_R", "MdLF_L", "MdLF_R",
    "MLF_L", "MLF_R", "ML_L", "ML_R", "OPT_L", "OPT_R",
    "OR_L", "OR_R", "STT_L", "STT_R", "UF_L", "UF_R", "V",
]

# How a tract name becomes a file name in each space of the PPMI derivatives.
SPACE_STEMS = {
    "rec_bundles": "moved_{tract}__recognized",
    "org_bundles": "streamlines_moved_{tract}__labels__recognized_orig",
}

# Smallest bundle that is used at all.
MIN_STREAMLINES = 5


def file_stem(tract, space):
    """File name (without extension) of ``tract`` in ``space``."""
    return SPACE_STEMS[space].format(tract=tract)


def list_subjects(data_root, group):
    """Subject folders of ``group``, sorted so runs are reproducible."""
    root = os.path.join(data_root, group)
    if not os.path.isdir(root):
        raise FileNotFoundError(f"No such group directory: {root}")
    return sorted(d for d in os.listdir(root)
                  if os.path.isdir(os.path.join(root, d)))


def bundle_file(data_root, group, subject, space, tract):
    """Path of a subject's bundle, as ``.trk`` or ``.trx``, or None."""
    base = os.path.join(data_root, group, subject, space,
                        file_stem(tract, space))
    for ext in (".trk", ".trx"):
        if os.path.exists(base + ext):
            return base + ext
    return None


def load_bundle(path, *, n_stream=None, n_point=None, rng=None):
    """Load a bundle and optionally subsample and resample it.

    Parameters
    ----------
    path : str
        ``.trk`` or ``.trx`` file.
    n_stream : int, optional
        Keep at most this many streamlines, chosen at random with ``rng``.
    n_point : int, optional
        Resample every streamline to this many points.
    rng : numpy.random.Generator or RandomState, optional
        Random generator used for the streamline selection.

    Returns
    -------
    list of ndarray or None
        The streamlines, or None if the bundle has fewer than
        ``MIN_STREAMLINES`` streamlines.
    """
    sft = load_tractogram(path, "same", bbox_valid_check=False)
    if len(sft.streamlines) < MIN_STREAMLINES:
        return None
    points, offsets = unlist_streamlines(sft.streamlines)
    bundle = relist_streamlines(points, offsets)
    if n_stream:
        bundle = select_random_set_of_streamlines(bundle, n_stream, rng=rng)
    if n_point:
        bundle = set_number_of_points(bundle, n_point)
    return bundle


def load_cohort(data_root, group, space, tract, *, n_stream=None,
                n_point=None, rng=None, min_streamlines=MIN_STREAMLINES):
    """Load ``tract`` for every subject of ``group``.

    Returns
    -------
    subjects : list of str
        Subjects whose bundle was loaded.
    bundles : list
        Their bundles, in the same order.
    skipped : dict
        Subject -> reason, for the ones left out.
    """
    subjects, bundles, skipped = [], [], {}
    for subject in list_subjects(data_root, group):
        path = bundle_file(data_root, group, subject, space, tract)
        if path is None:
            skipped[subject] = "missing"
            continue
        bundle = load_bundle(path, n_stream=n_stream, n_point=n_point, rng=rng)
        if bundle is None or len(bundle) < min_streamlines:
            skipped[subject] = "too few streamlines"
            continue
        subjects.append(subject)
        bundles.append(bundle)
    return subjects, bundles, skipped


def parse_tracts(values, default):
    """Expand a command-line tract list; ``all`` means all 30 tracts."""
    if not values:
        return list(default)
    names = [v.strip() for item in values for v in item.split(",") if v.strip()]
    if [n.lower() for n in names] == ["all"]:
        return list(ALL_TRACTS)
    return names
