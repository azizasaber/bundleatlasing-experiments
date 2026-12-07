"""Measures used to compare bundles in the paper.

Distance and similarity between two bundles
    ``bmd``        bundle minimum distance, in mm^2 (see below)
    ``bmd_norm``   BMD on the MDF normalised by the mean streamline length
    ``ba``         bundle adjacency (BAdj), DIPY's ``ba_analysis``
    ``jaccard``    Jaccard index of the two voxel masks
    ``dice``       Dice coefficient of the two voxel masks
    ``overlap``    fraction of the first bundle's voxels covered by the second
    ``overreach``  voxels of the second bundle outside the first, relative to
                   the size of the first

Geometry of one bundle
    ``volume_vox``, ``surface_area_vox``, ``mean_length``, ``span``

All streamlines are assumed to be resampled to the same number of points
before ``bmd``, ``bmd_norm`` and ``ba`` are computed.

BMD units. ``bmd`` returns ``0.25 * (d1 + d2) ** 2``, where d1 and d2 are the
mean distances of each bundle's streamlines to their nearest streamline in the
other bundle. This is the form minimised by streamline linear registration
(``dipy.align.streamlinear.BundleMinDistanceMetric``) and the form reported in
the paper, so its unit is mm^2. ``bmd_linear`` gives ``0.5 * (d1 + d2)`` in mm.

Voxel masks. Points are placed on a 1 mm grid shared by both bundles and
anchored at their joint minimum corner. Each streamline is first resampled to
``n_point`` points (600 by default) so that consecutive points are closer than
a voxel and the mask has no gaps along the streamline.
"""

import numpy as np
from dipy.align.bundlemin import distance_matrix_mdf
from dipy.segment.bundles import ba_analysis
from dipy.tracking.streamline import set_number_of_points, unlist_streamlines
from dipy.tracking.streamlinespeed import length

MASK_N_POINT = 600

# Whether a larger value is better, per measure.
HIGHER_IS_BETTER = {
    "bmd": False, "bmd_linear": False, "bmd_norm": False, "ba": True,
    "jaccard": True, "dice": True, "overlap": True, "overreach": False,
}
# Measures that depend on which bundle comes first.
DIRECTED = {"overlap", "overreach"}


# ------------------------------------------------------------ streamline space
def _mean_min_distances(D):
    """Mean distance from each bundle to its nearest streamline in the other."""
    return np.min(D, axis=1).mean(), np.min(D, axis=0).mean()


def bmd(bundle1, bundle2):
    """Bundle minimum distance in mm^2, as reported in the paper."""
    d1, d2 = _mean_min_distances(distance_matrix_mdf(bundle1, bundle2))
    return 0.25 * (d1 + d2) ** 2


def bmd_linear(bundle1, bundle2):
    """Bundle minimum distance in mm."""
    d1, d2 = _mean_min_distances(distance_matrix_mdf(bundle1, bundle2))
    return 0.5 * (d1 + d2)


def mdf_norm_matrix(bundle1, bundle2):
    """MDF matrix divided by the mean length of each streamline pair, in %."""
    D = distance_matrix_mdf(bundle1, bundle2)
    mean_len = (length(bundle1)[:, None] + length(bundle2)[None, :]) / 2
    return 100 * D / mean_len


def bmd_norm(bundle1, bundle2):
    """BMD computed on the length-normalised MDF (BMD-n)."""
    d1, d2 = _mean_min_distances(mdf_norm_matrix(bundle1, bundle2))
    return 0.25 * (d1 + d2) ** 2


def bundle_adjacency(bundle1, bundle2, *, threshold=6.0, n_point=20):
    """Bundle adjacency (BAdj) with DIPY's default 6 mm threshold."""
    return ba_analysis(bundle1, bundle2, nb_pts=n_point, threshold=threshold)


# ------------------------------------------------------------------ voxel space
def _points(bundle, n_point):
    if len(bundle) == 0:
        return np.zeros((0, 3))
    return unlist_streamlines(set_number_of_points(bundle, n_point))[0]


def _mask(points, origin, shape):
    mask = np.zeros(shape, dtype=bool)
    if len(points):
        mask[tuple(np.round(points - origin).astype(int).T)] = True
    return mask


def voxel_masks(bundle1, bundle2, *, n_point=MASK_N_POINT):
    """Binary 1 mm masks of two bundles on a shared grid."""
    p1, p2 = _points(bundle1, n_point), _points(bundle2, n_point)
    both = np.vstack((p1, p2))
    if len(both) == 0:
        return np.zeros((1, 1, 1), bool), np.zeros((1, 1, 1), bool)
    origin = both.min(axis=0)
    shape = np.round(both - origin).astype(int).max(axis=0) + 1
    return _mask(p1, origin, shape), _mask(p2, origin, shape)


def _ratio(num, den):
    return float(num) / den if den else 0.0


def overlap_stats(bundle1, bundle2, *, n_point=MASK_N_POINT):
    """Voxel counts of each bundle, their intersection and their union."""
    m1, m2 = voxel_masks(bundle1, bundle2, n_point=n_point)
    return {"size1": int(m1.sum()), "size2": int(m2.sum()),
            "intersection": int((m1 & m2).sum()),
            "union": int((m1 | m2).sum())}


def jaccard(bundle1, bundle2):
    s = overlap_stats(bundle1, bundle2)
    return _ratio(s["intersection"], s["union"])


def dice(bundle1, bundle2):
    s = overlap_stats(bundle1, bundle2)
    return _ratio(2 * s["intersection"], s["size1"] + s["size2"])


def overlap(bundle1, bundle2):
    """Fraction of ``bundle1``'s voxels that ``bundle2`` also covers."""
    s = overlap_stats(bundle1, bundle2)
    return _ratio(s["intersection"], s["size1"])


def overreach(bundle1, bundle2):
    """Voxels of ``bundle2`` outside ``bundle1``, relative to ``bundle1``."""
    s = overlap_stats(bundle1, bundle2)
    return _ratio(s["size2"] - s["intersection"], s["size1"])


# -------------------------------------------------------------- single bundles
def volume_vox(bundle, *, n_point=MASK_N_POINT):
    """Number of 1 mm voxels the bundle occupies (mm^3)."""
    return int(voxel_masks(bundle, [], n_point=n_point)[0].sum())


def surface_area_vox(bundle, *, n_point=MASK_N_POINT):
    """Exposed voxel faces of the bundle mask (mm^2)."""
    mask = np.pad(voxel_masks(bundle, [], n_point=n_point)[0], 1)
    inner = mask[1:-1, 1:-1, 1:-1]
    area = 0
    for axis in range(3):
        for shift in (1, -1):
            area += int((inner & ~np.roll(mask, shift, axis=axis)
                         [1:-1, 1:-1, 1:-1]).sum())
    return area


def mean_length(bundle):
    """Mean streamline length (mm)."""
    return float(np.mean(length(bundle))) if len(bundle) else 0.0


def span(bundle):
    """Mean distance between the two endpoints of each streamline (mm)."""
    if len(bundle) == 0:
        return 0.0
    ends = np.array([[s[0], s[-1]] for s in bundle])
    return float(np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1).mean())


# ------------------------------------------------------------------- dispatch
MEASURES = {
    "bmd": bmd, "bmd_linear": bmd_linear, "bmd_norm": bmd_norm,
    "ba": bundle_adjacency, "jaccard": jaccard, "dice": dice,
    "overlap": overlap, "overreach": overreach,
}


def compare(bundle1, bundle2, measure, *, symmetric=False):
    """Compute ``measure`` between two bundles.

    With ``symmetric=True`` a directed measure (overlap, overreach) is
    averaged over both orders, which is how registered pairs are scored.
    """
    func = MEASURES[measure]
    value = func(bundle1, bundle2)
    if symmetric and measure in DIRECTED:
        value = 0.5 * (value + func(bundle2, bundle1))
    return value
