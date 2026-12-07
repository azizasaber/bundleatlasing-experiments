"""Download the public data used by the experiments.

    python 00_fetch_data.py --out data/ppmi              # what the paper uses
    python 00_fetch_data.py --out data/ppmi --quick      # 2 tracts, for a test
    python 00_fetch_data.py --out data/ppmi --source PPMI_data.tar.gz

The PPMI archive is a single 31.7 GB file, so the whole file is always read,
but only the requested tracts are written (about 1 GB for the paper's tracts
in both spaces). The HCP-842 reference atlas is fetched by DIPY into
``~/.dipy``.
"""

import argparse

from ba_experiments.data import (PPMI_DOI, PPMI_URL, extract_ppmi,
                                 hcp842_bundles_dir)
from ba_experiments.io import parse_tracts
from ba_experiments.paper import (ATLAS_TRACTS, QUICK_TRACTS,
                                  REGISTRATION_TRACTS)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, help="Destination data root.")
    p.add_argument("--tracts", nargs="+",
                   help="Tracts to keep ('all' for all 30). Default: the "
                        "tracts of the paper's PPMI experiments.")
    p.add_argument("--groups", nargs="+", default=["control", "patient"])
    p.add_argument("--spaces", nargs="+",
                   default=["rec_bundles", "org_bundles"],
                   help="rec_bundles (MNI, atlases) and/or org_bundles "
                        "(native, registration).")
    p.add_argument("--quick", action="store_true",
                   help=f"Only {' and '.join(QUICK_TRACTS)}.")
    p.add_argument("--source", default=PPMI_URL,
                   help="URL or local path of PPMI_data.tar.gz.")
    p.add_argument("--skip-ppmi", action="store_true")
    a = p.parse_args()

    default = QUICK_TRACTS if a.quick else sorted(
        set(REGISTRATION_TRACTS) | set(ATLAS_TRACTS))
    tracts = parse_tracts(a.tracts, default)

    print(f"HCP-842 reference atlas: {hcp842_bundles_dir()}")
    if a.skip_ppmi:
        return
    print(f"PPMI derivatives ({PPMI_DOI}), tracts: {', '.join(tracts)}")
    n = extract_ppmi(a.out, groups=a.groups, spaces=a.spaces, tracts=tracts,
                     source=a.source)
    print(f"Wrote {n} files under {a.out}")


if __name__ == "__main__":
    main()
