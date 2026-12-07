"""Public data used by the experiments.

PPMI bundles
    DIPY Processed PPMI Data Derivatives (Chandio et al.), CC BY 4.0,
    https://doi.org/10.35092/yhjc.12033390 -- 32 healthy controls and 32
    Parkinson's disease patients, 30 RecoBundles tracts each, in MNI space
    (``rec_bundles``) and in native space (``org_bundles``). It is one
    31.7 GB ``.tar.gz``; :func:`extract_ppmi` streams it and keeps only the
    requested tracts, so the disk only holds what is used.

Reference atlases
    HCP-842 (Yeh et al., 2018) as distributed with DIPY, i.e. the 30-bundle
    RecoBundles model atlas, https://doi.org/10.6084/m9.figshare.12089652.
    Any other atlas stored as one ``<TRACT>.trk`` file per tract (e.g.
    HCP-1065) can be passed as a folder.
"""

import glob
import os
import tarfile
import urllib.request

from ba_experiments.io import ALL_TRACTS, SPACE_STEMS, file_stem

PPMI_URL = "https://ndownloader.figshare.com/files/22121502"
PPMI_DOI = "https://doi.org/10.35092/yhjc.12033390"
PPMI_GROUPS = ("control", "patient")


def _wanted(name, groups, spaces, stems):
    """Archive member ``subjects/<group>/<subject>/<space>/<file>``?"""
    parts = name.split("/")
    if len(parts) != 5 or parts[0] != "subjects":
        return False
    _, group, _, space, fname = parts
    stem, _ = os.path.splitext(fname)
    return group in groups and space in spaces and stem in stems[space]


def extract_ppmi(out_dir, *, groups=PPMI_GROUPS, spaces=("rec_bundles",),
                 tracts=ALL_TRACTS, source=PPMI_URL, verbose=True):
    """Extract selected PPMI bundles into ``out_dir/<group>/<subject>/<space>``.

    Parameters
    ----------
    out_dir : str
        Destination; becomes the ``data_root`` of the other scripts.
    groups, spaces, tracts : sequence of str
        What to keep.
    source : str
        URL of the archive (default: the figshare record) or the path of an
        already downloaded ``PPMI_data.tar.gz``.

    Returns
    -------
    int
        Number of files written.
    """
    stems = {space: {file_stem(t, space) for t in tracts} for space in spaces}
    unknown = set(spaces) - set(SPACE_STEMS)
    if unknown:
        raise ValueError(f"Unknown space(s): {sorted(unknown)}")

    if os.path.exists(source):
        stream = open(source, "rb")
    else:
        if verbose:
            print(f"Streaming {source} (31.7 GB); only the selected tracts "
                  "are written to disk.", flush=True)
        stream = urllib.request.urlopen(source)

    n_written = 0
    with stream, tarfile.open(fileobj=stream, mode="r|gz") as archive:
        for member in archive:
            if not member.isfile() or not _wanted(member.name, groups, spaces,
                                                  stems):
                continue
            # drop the leading "subjects/" so out_dir is the data root
            rel = member.name.split("/", 1)[1]
            dest = os.path.join(out_dir, *rel.split("/"))
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            with archive.extractfile(member) as src, open(dest, "wb") as dst:
                dst.write(src.read())
            n_written += 1
            if verbose and n_written % 100 == 0:
                print(f"  {n_written} files", flush=True)
    return n_written


def hcp842_bundles_dir():
    """Folder of the 30 HCP-842 bundles, downloaded by DIPY if needed."""
    from dipy.data import fetch_30_bundle_atlas_hcp842, get_bundle_atlas_hcp842

    fetch_30_bundle_atlas_hcp842()
    _, pattern = get_bundle_atlas_hcp842(size=30)
    return os.path.dirname(str(pattern))


def reference_bundle(folder, tract):
    """``<TRACT>.trk`` anywhere below ``folder`` (atlases often group tracts
    into category subfolders), or None."""
    direct = os.path.join(folder, f"{tract}.trk")
    if os.path.exists(direct):
        return direct
    hits = glob.glob(os.path.join(folder, "**", f"{tract}.trk"), recursive=True)
    return sorted(hits)[0] if hits else None
