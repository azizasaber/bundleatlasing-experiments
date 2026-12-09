"""Pairwise bundle registration with the three methods compared in the paper.

``slr``         streamline linear registration: ``bundle1`` is moved onto
                ``bundle2``, which stays where it is.
``hslr``        halfway SLR: both bundles are moved half of the way towards
                each other, with ``JointBundleMinDistanceMetric``.
``bundlewarp``  nonlinear BundleWarp: ``bundle1`` is deformed onto ``bundle2``.

All of them are DIPY's own implementations, the same ones the atlas builder
``dipy.atlasing.bundles.compute_atlas_bundle`` uses.
"""

import numpy as np
# imported here rather than on first use, so that a timed registration never
# includes the import (BundleWarp's module also loads pandas)
from dipy.align import streamwarp
from dipy.align.streamlinear import StreamlineLinearRegistration
from dipy.tracking.streamline import Streamlines

METHODS = ("slr", "hslr", "bundlewarp")

# BundleWarp settings of the paper (DIPY defaults except where noted).
BUNDLEWARP_KWARGS = {"alpha": 0.5, "beta": 20, "max_iter": 15}


def _bundlewarp(static, moving, rng):
    """DIPY's BundleWarp with a seeded QuickBundles step.

    BundleWarp starts with ``slr_with_qbx``, whose QuickBundles clustering is
    random and is not seeded by ``bundlewarp`` itself, so repeated runs on the
    same input differ slightly. Passing ``rng`` to that step makes the result
    repeatable; the method is otherwise unchanged.
    """
    original = streamwarp.slr_with_qbx

    def seeded(*args, **kwargs):
        kwargs.setdefault("rng", rng)
        return original(*args, **kwargs)

    streamwarp.slr_with_qbx = seeded
    try:
        deformed, *_ = streamwarp.bundlewarp(static, moving,
                                             **BUNDLEWARP_KWARGS)
    finally:
        streamwarp.slr_with_qbx = original
    return deformed


def register_pair(bundle1, bundle2, method, *, x0="affine", seed=0):
    """Register two bundles.

    Parameters
    ----------
    bundle1, bundle2 : sequence of ndarray
        Streamlines, all resampled to the same number of points.
    method : {'slr', 'hslr', 'bundlewarp'}
    x0 : str
        Transformation of the linear methods ('rigid', 'similarity',
        'affine', ...). Not used by BundleWarp.
    seed : int
        Seed of BundleWarp's clustering step (the linear methods are
        deterministic).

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
        # bundle1 in the "static" slot, as in the paper's experiments: the
        # halfway parametrisation is not symmetric in the two slots, so the
        # order changes the optimiser's path slightly
        srm = StreamlineLinearRegistration(x0=x0, halfway=True).optimize(
            static=bundle1, moving=bundle2)
        moved1, moved2 = srm.transform(bundle1, bundle2)
        return Streamlines(moved1), Streamlines(moved2)

    if method == "bundlewarp":
        deformed = _bundlewarp(Streamlines(bundle2), Streamlines(bundle1),
                               np.random.default_rng(seed))
        return Streamlines(deformed), Streamlines(bundle2)

    raise ValueError(f"Unknown method {method!r}; choose from {METHODS}.")
