"""Test the caprifilter module."""

import csv
import shutil
from pathlib import Path

import pytest

from haddock.libs.libontology import PDBFile
from haddock.modules.analysis.caprifilter import DEFAULT_CONFIG, HaddockModule

from . import golden_data


def write_blown_up_model(source: Path, destination: Path) -> None:
    """Copy a PDB file with the Y coordinate of its first CA overflowed."""
    lines = source.read_text().splitlines(keepends=True)
    idx = next(i for i, line in enumerate(lines) if line[12:16].strip() == "CA")
    lines[idx] = lines[idx][:38] + "*" * 8 + lines[idx][46:]
    destination.write_text("".join(lines))


def read_tsv(fname: Path) -> list[dict[str, str]]:
    """Read a caprifilter tsv file as one dictionary per row."""
    with open(fname) as fh:
        rows = (line for line in fh if not line.startswith("#"))
        return list(csv.DictReader(rows, delimiter="\t"))


@pytest.fixture
def caprifilter_with_blown_up_model(mocker, monkeypatch, tmp_path):
    """Caprifilter module with three models, of which the second is blown up."""
    monkeypatch.chdir(tmp_path)
    shutil.copy(Path(golden_data, "protprot_complex_1.pdb"), "good_1.pdb")
    shutil.copy(Path(golden_data, "protprot_complex_2.pdb"), "good_2.pdb")
    write_blown_up_model(Path(golden_data, "protprot_complex_1.pdb"), Path("blown.pdb"))

    module = HaddockModule(order=0, path=tmp_path, init_params=DEFAULT_CONFIG)
    module.params["reference_fname"] = Path("good_1.pdb")
    module.params["filter_by"] = ["irmsd"]
    # good_2.pdb has an irmsd of 8.327, so both good models pass this filter
    module.params["irmsd_filter_cutoff"] = 10.0
    module.params["irmsd_filter_out"] = "above"
    module.previous_io = mocker.Mock()
    module.previous_io.retrieve_models.return_value = [
        PDBFile("good_1.pdb", path=".", score=-100.0),
        PDBFile("blown.pdb", path=".", score=5400.0),
        PDBFile("good_2.pdb", path=".", score=-50.0),
    ]
    mocker.patch.object(module, "export_io_models")
    return module


def test_caprifilter_skips_blown_up_model(caprifilter_with_blown_up_model, caplog):
    """A model that cannot be evaluated is removed, the others are still filtered."""
    caprifilter_with_blown_up_model._run()

    assert "skipping 1 model(s) that could not be evaluated: blown.pdb" in caplog.text

    kept = [model.file_name for model in caprifilter_with_blown_up_model.output_models]
    assert kept == ["good_1.pdb", "good_2.pdb"]

    # good_2.pdb comes after the skipped model: it must keep its own values
    observed = [
        (Path(row["model"]).name, row["score"], row["irmsd"])
        for row in read_tsv(Path("caprifilter.tsv"))
    ]
    assert observed == [
        ("good_1.pdb", "-100.000", "0.000"),
        ("good_2.pdb", "-50.000", "8.327"),
    ]


def test_caprifilter_fails_if_no_model_can_be_evaluated(
    caprifilter_with_blown_up_model,
):
    """The module stops with a clear error when every model is skipped."""
    previous_io = caprifilter_with_blown_up_model.previous_io
    previous_io.retrieve_models.return_value = [
        model
        for model in previous_io.retrieve_models.return_value
        if model.file_name == "blown.pdb"
    ]
    with pytest.raises(RuntimeError, match="None of the models could be evaluated"):
        caprifilter_with_blown_up_model._run()
