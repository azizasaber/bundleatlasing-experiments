"""End-to-end check on DIPY's small example bundles (5 subjects, a few
minutes): registration, atlas construction, validation and tables."""

import os
import shutil
import subprocess
import sys

import numpy as np
import pytest
from dipy.data.fetcher import extract_example_tracts

from ba_experiments import measures
from ba_experiments.io import file_stem, load_bundle
from ba_experiments.registration import register_pair

SCRIPTS = os.path.join(os.path.dirname(__file__), os.pardir, "scripts")


@pytest.fixture(scope="module")
def data_root(tmp_path_factory):
    """DIPY's example bundles laid out like the PPMI derivatives."""
    src = tmp_path_factory.mktemp("example")
    extract_example_tracts(str(src))
    root = tmp_path_factory.mktemp("data")
    for subject in sorted(os.listdir(src)):
        if not os.path.isdir(src / subject):
            continue
        for space in ("rec_bundles", "org_bundles"):
            dest = root / "control" / subject / space
            dest.mkdir(parents=True)
            for tract in ("AF_L", "CST_R"):
                shutil.copy(src / subject / f"{tract}.trk",
                            dest / f"{file_stem(tract, space)}.trk")
    return root


def run(script, *args):
    subprocess.run([sys.executable, os.path.join(SCRIPTS, script), *map(str, args)],
                   check=True)


def test_measures_identity(data_root):
    path = data_root / "control" / sorted(os.listdir(data_root / "control"))[0] \
        / "rec_bundles" / f"{file_stem('AF_L', 'rec_bundles')}.trk"
    b = load_bundle(str(path), n_stream=100, n_point=20,
                    rng=np.random.RandomState(0))
    assert measures.bmd(b, b) == pytest.approx(0)
    assert measures.jaccard(b, b) == 1
    assert measures.dice(b, b) == 1
    assert measures.overlap(b, b) == 1
    assert measures.overreach(b, b) == 0
    assert measures.bundle_adjacency(b, b) == pytest.approx(1)
    assert measures.volume_vox(b) > 0 and measures.surface_area_vox(b) > 0


def test_hslr_moves_both_and_slr_one(data_root):
    subjects = sorted(os.listdir(data_root / "control"))
    rng = np.random.RandomState(0)
    b1, b2 = (load_bundle(str(data_root / "control" / s / "org_bundles" /
                              f"{file_stem('AF_L', 'org_bundles')}.trk"),
                          n_stream=100, n_point=20, rng=rng)
              for s in subjects[:2])
    r1, r2 = register_pair(b1, b2, "slr")
    assert np.allclose(np.concatenate(r2), np.concatenate(b2))
    h1, h2 = register_pair(b1, b2, "hslr")
    assert not np.allclose(np.concatenate(h2), np.concatenate(b2))
    assert measures.bmd(h1, h2) < measures.bmd(b1, b2)


def test_end_to_end(data_root, tmp_path):
    res = tmp_path / "results"
    run("01_registration.py", "--data-root", data_root, "--out",
        res / "registration", "--tracts", "AF_L", "--n-pairs", 3,
        "--n-stream", 100, "--n-jobs", 1)
    run("02_build_atlases.py", "--data-root", data_root, "--out",
        res / "atlases", "--tracts", "AF_L", "--n-stream-max", 300)
    assert (res / "atlases" / "control_rec_bundles_hslr" / "AF_L.trk").exists()
    run("03_validate_atlases.py", "--data-root", data_root, "--out",
        res / "validation", "--built", res / "atlases", "--tracts", "AF_L",
        "--no-hcp842", "--n-jobs", 1)
    run("04_tables_figures.py", "--registration", res / "registration",
        "--validation", res / "validation", "--out", res / "paper")
    subjects = sorted(os.listdir(data_root / "control"))[:2]
    run("06_figure9_repeated_registration.py", "--data-root", data_root,
        "--out", res / "paper", "--subjects", *subjects, "--tracts", "AF_L",
        "--n-iter", 2, "--n-stream", 50)
    made = sorted(os.listdir(res / "paper"))
    assert made == sorted([
        "Figure_9_repeated_registration.pdf", "Figure_10_volume_change.pdf",
        "Table_A4_registration_volume_time.tex",
        "Table_A5_registration_accuracy.tex",
        "Table_A22_registration_time.tex",
        "Table_1_atlas_closeness_control.tex",
        "Table_A2_atlas_closeness_control_full.tex"]), made
