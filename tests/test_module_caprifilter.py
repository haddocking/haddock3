"""Test the caprifilter module."""

from pathlib import Path

from haddock.modules.analysis.caprifilter import HaddockModule


def test_caprifilter_skips_blown_up_model(
    models_with_blown_up, mocker, caplog, tmp_path
):
    """A failed model is skipped and the next one keeps its own values."""
    module = HaddockModule(order=0, path=tmp_path)
    module.params["reference_fname"] = models_with_blown_up[0].rel_path
    module.params["filter_by"] = ["irmsd"]
    module.params["irmsd_filter_cutoff"] = 10.0
    module.previous_io = mocker.Mock()
    module.previous_io.retrieve_models.return_value = models_with_blown_up
    mocker.patch.object(module, "export_io_models")
    module._run()

    assert "could not be evaluated: blown.pdb" in caplog.text
    # score and irmsd of each model
    lines = Path("caprifilter.tsv").read_text().splitlines()
    rows = [line.split()[1:] for line in lines if not line.startswith("#")][1:]
    assert rows == [["-100.000", "0.000"], ["-50.000", "8.327"]]
