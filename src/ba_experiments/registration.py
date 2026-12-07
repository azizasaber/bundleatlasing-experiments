"""Pairwise bundle registration with the three methods compared in the paper.

``slr``         streamline linear registration: ``bundle1`` is moved onto
                ``bundle2``, which stays where it is.
``hslr``        halfway SLR: both bundles are moved half of the way towards
                each other, with ``JointBundleMinDistanceMetric``.
``bundlewarp``  nonlinear BundleWarp: ``bundle1`` is deformed onto ``bundle2``.

All of them are DIPY's own implementations, the same ones the atlas builder
``dipy.atlasing.bundles.compute_atlas_bundle`` uses.
"""

from dipy.align.streamlinear import StreamlineLinearRegistration
from dipy.tracking.streamline import Streamlines

METHODS = ("slr", "hslr", "bundlewarp")

# BundleWarp settings of the paper (DIPY defaults except where noted).
BUNDLEWARP_KWARGS = {"alpha": 0.5, "beta": 20, "max_iter": 15}


def register_pair(bundle1, bundle2, method, *, x0="affine"):
    """Register two bundles.

    Parameters
    ----------
    bundle1, bundle2 : sequence of ndarray
        Streamlines, all resampled to the same number of points.
    method : {'slr', 'hslr', 'bundlewarp'}
    x0 : str
        Transformation of the linear methods ('rigid', 'similarity',
        'affine', ...). Not used by BundleWarp.

    Returns
    -------
    moved1, moved2 : Streamlines
        Both bundles after registration. With SLR and BundleWarp ``moved2``
        is ``bundle2`` unchanged.
    """
    if method == "slr":
        srm = StreamlineLinearRegistration(x0=x0).optimize(
            static=bundle2, moving=bundle1)
        return Streamlines(srm.transform(bundle1)), Streamlines(bundle2)

    if method == "hslr":
        srm = StreamlineLinearRegistration(x0=x0, halfway=True).optimize(
            static=bundle2, moving=bundle1)
        moved2, moved1 = srm.transform(bundle2, bundle1)
        return Streamlines(moved1), Streamlines(moved2)

    if method == "bundlewarp":
        from dipy.align.streamwarp import bundlewarp

        deformed, *_ = bundlewarp(Streamlines(bundle2), Streamlines(bundle1),
                                  **BUNDLEWARP_KWARGS)
        return Streamlines(deformed), Streamlines(bundle2)

    raise ValueError(f"Unknown method {method!r}; choose from {METHODS}.")
