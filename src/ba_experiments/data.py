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
import http.client
import io
import os
import tarfile
import time
import urllib.request

from ba_experiments.io import ALL_TRACTS, SPACE_STEMS, file_stem

PPMI_URL = "https://ndownloader.figshare.com/files/22121502"
PPMI_DOI = "https://doi.org/10.35092/yhjc.12033390"
PPMI_GROUPS = ("control", "patient")


class _ResumingDownload(io.RawIOBase):
    """Read-only stream over a URL that reconnects where it stopped.

    A 31.7 GB download over a home connection often drops at some point. On
    a dropped or stalled connection this reopens the URL with an HTTP Range
    request from the current byte, so the consumer (here a streaming tar
    reader) never notices.
    """

    def __init__(self, url, *, retries=30, timeout=60, verbose=True):
        self.url, self.retries, self.timeout = url, retries, timeout
        self.verbose = verbose
        self.pos = 0
        self.size = None
        self._open()

    def _open(self):
        headers = {"Range": f"bytes={self.pos}-"} if self.pos else {}
        request = urllib.request.Request(self.url, headers=headers)
        self._resp = urllib.request.urlopen(request, timeout=self.timeout)
        if self.pos and self._resp.status != 206:
            raise OSError("The server does not support resuming downloads.")
        if self.size is None:
            length = self._resp.headers.get("Content-Length")
            self.size = int(length) if length else None

    def readable(self):
        return True

    def readinto(self, buffer):
        for attempt in range(self.retries + 1):
            try:
                n = self._resp.readinto(buffer)
                if n or self.size is None or self.pos >= self.size:
                    self.pos += n
                    return n
                raise http.client.IncompleteRead(b"")  # closed too early
            except (OSError, http.client.HTTPException) as exc:
                if attempt == self.retries:
                    raise
                if self.verbose:
                    print(f"  connection lost at {self.pos / 1e9:.1f} GB "
                          f"({type(exc).__name__}); resuming", flush=True)
                time.sleep(min(60, 2 ** attempt))
                try:
                    self._resp.close()
                    self._open()
                except (OSError, http.client.HTTPException):
                    continue  # counts as a failed attempt; try again
        return 0

    def close(self):
        self._resp.close()
        super().close()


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
        stream = io.BufferedReader(_ResumingDownload(source, verbose=verbose),
                                   buffer_size=1 << 20)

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
