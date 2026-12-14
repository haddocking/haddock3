"""Test finding the best structures in libplots."""

import os
import re

from pathlib import Path

import pandas as pd
import pytest
import tempfile

from haddock.libs.libplots import (
    _generate_clustered_table_html,
    _generate_unclustered_table_html,
    box_plot_handler,
    clt_table_handler,
    create_other_cluster,
    find_best_struct,
    make_alascan_plot,
    make_rnascan_plot,
    offline_js_manager,
    scatter_plot_handler,
    read_capri_table,
)
from . import data_folder, golden_data, has_chrome


@pytest.fixture(name="example_capri_ss")
def fixture_example_capri_ss():
    """Provide example capri_ss.tsv filepath."""
    return Path(golden_data, "capri_ss_example.tsv")


@pytest.fixture(name="loaded_capri_ss")
def fixture_loaded_capri_ss(example_capri_ss):
    """Provide loaded example capri_ss.tsv."""
    return read_capri_table(example_capri_ss)


@pytest.fixture(name="example_capri_clt")
def fixture_example_capri_clt():
    """Provide example capri_clt.tsv filepath."""
    return Path(golden_data, "capri_clt_example.tsv")


@pytest.fixture(name="cluster_ranking")
def fixture_cluster_ranking(example_capri_clt):
    """Provide top 10 ranking from capri_clt.tsv."""
    from haddock.clis.cli_analyse import get_cluster_ranking

    _cluster_ranking = get_cluster_ranking(
        example_capri_clt,
        10,
    )
    return _cluster_ranking


def test_find_best_struct_best1(loaded_capri_ss):
    """Finds one best structure."""
    result = find_best_struct(loaded_capri_ss, 1)
    cluster1 = result[result["cluster_id"] == 1]

    expected = pd.DataFrame(
        {
            "cluster_id": {0: 1},
            "best1": {
                0: "../1_rigidbody/rigidbody_383.pdb",
            },
        }
    )
    pd.testing.assert_frame_equal(cluster1, expected)


def test_find_best_struct_best5_withmssing(loaded_capri_ss):
    """Finds 20 best structures if possible."""
    result = find_best_struct(loaded_capri_ss, 5)
    # cluster 37 has only 4 structures
    cluster37 = result[result["cluster_id"] == 37].reset_index(drop=True)
    expected = pd.DataFrame(
        {
            "cluster_id": {0: 37},
            "best1": {0: "../1_rigidbody/rigidbody_130.pdb"},
            "best2": {0: "../1_rigidbody/rigidbody_788.pdb"},
            "best3": {0: "../1_rigidbody/rigidbody_485.pdb"},
            "best4": {0: "../1_rigidbody/rigidbody_496.pdb"},
            "best5": {0: ""},
        }
    )
    pd.testing.assert_frame_equal(cluster37, expected)


def test_find_best_struct_bestdefault(loaded_capri_ss):
    """Finds 4 best structures if possible."""
    result = find_best_struct(loaded_capri_ss)
    cluster1 = result[result["cluster_id"] == 1]

    expected = pd.DataFrame(
        {
            "cluster_id": {0: 1},
            "best1": {0: "../1_rigidbody/rigidbody_383.pdb"},
            "best2": {0: "../1_rigidbody/rigidbody_265.pdb"},
            "best3": {0: "../1_rigidbody/rigidbody_231.pdb"},
            "best4": {0: "../1_rigidbody/rigidbody_218.pdb"},
        }
    )
    pd.testing.assert_frame_equal(cluster1, expected)


def test_find_best_struct_empty_column():
    ss_df = pd.DataFrame(
        {
            "cluster_id": [1, 1, 1],
            "model": [
                "../1_rigidbody/rigidbody_383.pdb",
                "../1_rigidbody/rigidbody_265.pdb",
                "../1_rigidbody/rigidbody_231.pdb",
            ],
            "model-cluster_ranking": [1, 2, 3],
            # Dont care about the rest of the columns, they are ignored by the function
        }
    )
    result = find_best_struct(ss_df, 1)
    expected = pd.DataFrame(
        {
            "cluster_id": {0: 1},
            "best1": {
                0: "../1_rigidbody/rigidbody_383.pdb",
            },
            # best2, best3 have been removed as they are empty
        }
    )
    pd.testing.assert_frame_equal(result, expected)


def test_create_other_cluster_nochange():
    clusters_df = pd.DataFrame(
        {
            "cluster_id": [1],
            "cluster_rank": [1],
            "n": [1],
            "caprieval_rank": [1],
            # Dont care about the rest of the columns, they are ignored by the function
        }
    )
    structs_df = pd.DataFrame(
        {
            "caprieval_rank": [1],
            "cluster_ranking": [1],
            "cluster_id": [1],
            "model-cluster_ranking": [1],
            # Dont care about the rest of the columns, they are ignored by the function
        }
    )
    new_clusters_df, new_structs_df = create_other_cluster(clusters_df, structs_df, 2)
    pd.testing.assert_frame_equal(new_structs_df, structs_df)
    pd.testing.assert_frame_equal(new_clusters_df, clusters_df)


def test_create_other_cluster_maxsamelen():
    clusters_df = pd.DataFrame(
        {
            "cluster_id": [1, 2],
            "cluster_rank": [1, 2],
            "n": [1, 1],
            "caprieval_rank": [1, 2],
            # Dont care about the rest of the columns, they are ignored by the function
        }
    )
    structs_df = pd.DataFrame(
        {
            "caprieval_rank": [1, 2],
            "cluster_ranking": [1, 2],
            "cluster_id": [1, 2],
            "model-cluster_ranking": [1, 2],
            # Dont care about the rest of the columns, they are ignored by the function
        }
    )
    new_clusters_df, new_structs_df = create_other_cluster(clusters_df, structs_df, 2)
    pd.testing.assert_frame_equal(new_structs_df, structs_df)
    pd.testing.assert_frame_equal(new_clusters_df, clusters_df)


def test_create_other_cluster_maxover():
    clusters_df = pd.DataFrame(
        {
            "cluster_id": [1, 2, 3],
            "cluster_rank": [1, 2, 3],
            "n": [1, 1, 2],
            "caprieval_rank": [1, 2, 3],
            "score": [1.0, 2.0, 3.0],
            "score_std": [0.0, 0.0, 0.0],
            # Dont care about the rest of the columns, they are ignored by the function
        }
    )
    structs_df = pd.DataFrame(
        {
            "caprieval_rank": [1, 2, 3, 4],
            "cluster_ranking": [1, 2, 3, 3],
            "cluster_id": [1, 2, 3, 3],
            "model-cluster_ranking": [1, 1, 1, 2],
            "score": [1.0, 2.0, 3.0, 4.0],
            # Dont care about the rest of the columns, they are ignored by the function
        }
    )
    new_clusters_df, new_structs_df = create_other_cluster(clusters_df, structs_df, 2)
    expected_clusters_df = pd.DataFrame(
        {
            "cluster_id": [1, "Other"],
            "cluster_rank": [1, 2],
            "n": [1, 3],
            "caprieval_rank": [1, 2],
            "score": [1.0, 3.0],
            "score_std": [0.0, 1.0],
            # Dont care about the rest of the columns, they are ignored by the function
        }
    )
    expected_structs_df = pd.DataFrame(
        {
            "caprieval_rank": [1, 2, 3, 4],
            "cluster_ranking": [1, 2, 2, 2],
            "cluster_id": [1, "Other", "Other", "Other"],
            "model-cluster_ranking": [1, 1, 2, 3],
            "score": [1.0, 2.0, 3.0, 4.0],
            # Dont care about the rest of the columns, they are ignored by the function
        }
    )
    pd.testing.assert_frame_equal(new_structs_df, expected_structs_df)
    pd.testing.assert_frame_equal(new_clusters_df, expected_clusters_df)


@pytest.fixture
def example_capri_ss_dashcluster():
    """Provide example capri_ss.tsv filename."""
    return Path(data_folder, "capri_ss_-cluster.tsv")


# TODO find a way to not duplicate this fixture from test_module_alascan.py
# maybe move to conftest.py file?
@pytest.fixture
def example_df_scan_clt():
    """Return example alascan clt DataFrame."""
    example_clt_data = [
        [
            "A",
            38,
            "ASP",
            "A-38-ASP",
            -2.0,
            -1.0,
            0.1,
            -0.4,
            0.04,
            -2.3,
            0.23,
            -0.5,
            0.05,
            -7.2,
            0.72,
            1.0,
        ],
        [
            "A",
            69,
            "LYS",
            "A-38-ASP",
            -0.0,
            1.0,
            0.1,
            -0.4,
            0.04,
            -2.3,
            0.23,
            -0.5,
            0.05,
            -7.2,
            0.72,
            1.0,
        ],
    ]
    columns = [
        "chain",
        "resnum",
        "resname",
        "full_resname",
        "score",
        "delta_score",
        "delta_score_std",
        "delta_vdw",
        "delta_vdw_std",
        "delta_elec",
        "delta_elec_std",
        "delta_desolv",
        "delta_desolv_std",
        "delta_bsa",
        "delta_bsa_std",
        "frac_pres",
    ]

    example_df_scan_clt = pd.DataFrame(example_clt_data, columns=columns)
    yield example_df_scan_clt


def test_make_alascan_plot(example_df_scan_clt, monkeypatch):
    """Test make_alascan_plot."""
    with tempfile.TemporaryDirectory() as tmpdir:
        monkeypatch.chdir(tmpdir)
        make_alascan_plot(example_df_scan_clt, clt_id="-")
        # assert existence of plot
        assert Path("scan_clt_-.html").exists()


def test_make_rnascan_plot(example_df_scan_clt, monkeypatch):
    """Test make_rnascan_plot produces one panel per energy component."""
    with tempfile.TemporaryDirectory() as tmpdir:
        monkeypatch.chdir(tmpdir)
        make_rnascan_plot(example_df_scan_clt, clt_id="-", scan_res="RNA base")
        out = Path("scan_clt_-.html")
        # assert existence of plot
        assert out.exists()
        html = out.read_text()
        # each energy component must have its own panel: 4 distinct x-axes
        axes = sorted(set(re.findall(r'"(xaxis\d*)"', html)))
        assert axes == ["xaxis", "xaxis2", "xaxis3", "xaxis4"]
        # and each panel is titled with its component
        for title in (
            "HADDOCK score",
            "van der Waals energy",
            "electrostatic energy",
            "desolvation energy",
        ):
            assert title in html


def test_plotly_cdn_url():
    """Test to obtain plotly cdn url function."""
    from plotly.io._utils import plotly_cdn_url

    plotly_cdn_full_url = plotly_cdn_url()
    assert type(plotly_cdn_full_url) == str


def test_plotly_offline():
    """Test to obtain plotly self contained javascript."""
    from plotly.offline.offline import get_plotlyjs

    plotly_self_contained = get_plotlyjs()
    assert type(plotly_self_contained) == str


def test_offline_js_manager():
    """Test offline manager behavior."""
    # Offline == True
    with tempfile.TemporaryDirectory(".") as tmpdir:
        figurepath = Path(tmpdir, "figure.html")
        offline_plotly_js = offline_js_manager(figurepath, offline=True)
        assert "plotly_bundle.js" in offline_plotly_js
        assert Path(tmpdir, "plotly_bundle.js").exists()
    # Offline == False
    from plotly.io._utils import plotly_cdn_url

    plotly_cdn_full_url = plotly_cdn_url()
    offline_plotly_js = offline_js_manager(tmpdir, offline=False)
    assert plotly_cdn_full_url in offline_plotly_js


def test_box_plot_handler(example_capri_ss, cluster_ranking, monkeypatch):
    """Test box plot generation without format definition."""
    initdir = os.getcwd()
    with tempfile.TemporaryDirectory() as tmpdir:
        monkeypatch.chdir(tmpdir)
        box_plot_handler(
            example_capri_ss.resolve(),
            cluster_ranking,
            None,  # When not set (default), goes for html file generation
            1.0,
        )
        assert len(list(Path(".").glob("*.html"))) > 0
        assert len(list(Path(".").glob("*.png"))) == 0


@has_chrome
def test_box_plot_handler_format(example_capri_ss, cluster_ranking, monkeypatch):
    """Test box plot generation with png format definition."""
    with tempfile.TemporaryDirectory() as tmpdir:
        monkeypatch.chdir(tmpdir)
        box_plot_handler(
            example_capri_ss.resolve(),
            cluster_ranking,
            "png",
            1.0,
        )
        assert len(list(Path(".").glob("*.html"))) > 0
        assert len(list(Path(".").glob("*.png"))) > 0


def test_scatter_plot_handler(example_capri_ss, cluster_ranking, monkeypatch):
    """Test scatter plot generation without format definition."""
    with tempfile.TemporaryDirectory() as tmpdir:
        monkeypatch.chdir(tmpdir)
        scatter_plot_handler(
            example_capri_ss.resolve(),
            cluster_ranking,
            None,  # When not set (default), goes for html file generation
            1.0,
        )
        assert len(list(Path(".").glob("*.html"))) > 0
        assert len(list(Path(".").glob("*.png"))) == 0


@has_chrome
def test_scatter_plot_handler_format(example_capri_ss, cluster_ranking, monkeypatch):
    """Test scatter plot generation with png format definition."""
    with tempfile.TemporaryDirectory() as tmpdir:
        monkeypatch.chdir(tmpdir)
        scatter_plot_handler(
            example_capri_ss.resolve(),
            cluster_ranking,
            "png",
            1.0,
        )
        assert len(list(Path(".").glob("*.html"))) > 0
        assert len(list(Path(".").glob("*.png"))) > 0


def test_clt_table_handler_model_paths_relative_to_report():
    """Model paths in the report table must resolve from analysis/NN_step_analysis/.

    The capri_ss.tsv `model` column holds paths relative to the
    `NN_caprieval/` directory (e.g. `../01_rigidbody/model.pdb`), but the
    report.html lives one directory deeper, in
    `analysis/NN_caprieval_analysis/report.html`. Links built straight from
    the tsv values therefore resolve to a non-existent location
    (e.g. `analysis/NN_caprieval_analysis/01_rigidbody/...`), causing a 404
    (see issue #1568). An extra `../` must be prepended so links resolve to
    `analysis/NN_caprieval_analysis/../../01_rigidbody/...`.
    """
    clt_file = Path(golden_data, "capri_clt_example.tsv")
    ss_file = Path(golden_data, "capri_ss_example.tsv")

    df = clt_table_handler(clt_file, ss_file)

    model_columns = [col for col in df.columns if col.startswith("best")]
    assert model_columns, "expected at least one best<N> model column"

    for col in model_columns:
        for model_path in df[col]:
            if not model_path:
                continue
            assert model_path.startswith("../../"), (
                f"model path {model_path!r} in column {col!r} should be "
                "relative to analysis/NN_step_analysis/ (prefixed with "
                "'../../')"
            )


def test_clt_table_handler_model_paths_relative_to_report_cleaned():
    """Same as above, but for a cleaned run where models are gzipped."""
    clt_file = Path(golden_data, "capri_clt_example.tsv")
    ss_file = Path(golden_data, "capri_ss_example.tsv")

    df = clt_table_handler(clt_file, ss_file, is_cleaned=True)

    model_columns = [col for col in df.columns if col.startswith("best")]
    assert model_columns, "expected at least one best<N> model column"

    for col in model_columns:
        for model_path in df[col]:
            if not model_path:
                continue
            assert model_path.startswith("../../"), (
                f"model path {model_path!r} in column {col!r} should be "
                "relative to analysis/NN_step_analysis/ (prefixed with "
                "'../../')"
            )
            assert model_path.endswith(".pdb.gz")


def test_clt_table_handler_model_paths_self_contained_cleaned():
    """Self-contained report of a cleaned run (issue #1785)."""
    clt_file = Path(golden_data, "capri_clt_example.tsv")
    ss_file = Path(golden_data, "capri_ss_example.tsv")
    # as built by cli_analyse.get_top_ranked_mapping for a cleaned run
    model = Path("../1_rigidbody/rigidbody_373.pdb.gz")
    mapping = {model: Path("summary/cluster_1_model_1.pdb")}

    df = clt_table_handler(
        clt_file, ss_file, is_cleaned=True, top_ranked_mapping=mapping
    )

    assert df["best1"].iloc[0] == "summary/cluster_1_model_1.pdb"
    assert df["best2"].iloc[0] == "../../1_rigidbody/rigidbody_339.pdb.gz"


def test_clustered_table_html():
    """Cluster table cells show mean ± std and models get a View button."""
    df = clt_table_handler(
        Path(golden_data, "capri_clt_example.tsv"),
        Path(golden_data, "capri_ss_example.tsv"),
    )
    html = _generate_clustered_table_html(df)
    assert '<td data-value="-36.38">-36.38 &plusmn; 1.39</td>' in html
    assert 'data-url="../../1_rigidbody/rigidbody_373.pdb"' in html


def test_clt_table_handler_unclustered_without_energies(tmp_path):
    """Unclustered step whose models have no energy terms (issue #1787)."""
    # columns and values from capri files of a caprieval step after disvis
    clt_file = Path(tmp_path, "capri_clt.tsv")
    clt_file.write_text("cluster_rank\tcluster_id\tscore\n-\t-\t-18.0\n")
    ss_file = Path(tmp_path, "capri_ss.tsv")
    ss_file.write_text(
        "model\tcaprieval_rank\tscore\tirmsd\n"
        "../1_disvis/disvis_2.pdb\t1\t-19\t11.027\n"
    )
    df = clt_table_handler(clt_file, ss_file)
    assert list(df.columns) == ["caprieval_rank", "model", "score", "irmsd", "id"]


def test_unclustered_table_html():
    """Structure table has one row per model, with a View button."""
    df = pd.DataFrame(
        {
            "caprieval_rank": [1],
            "model": ["../../01_rigidbody/rigidbody_62.pdb.gz"],
            "score": [-12.3],
            "id": ["62"],
        }
    )
    html = _generate_unclustered_table_html(df)
    assert '<td data-value="-12.3">-12.3</td>' in html
    assert 'data-url="../../01_rigidbody/rigidbody_62.pdb.gz"' in html
