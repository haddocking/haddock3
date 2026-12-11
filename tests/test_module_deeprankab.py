"""Tests for the DeepRank-Ab scoring module wrapper."""

from pathlib import Path

import pytest

from haddock.modules.scoring.deeprankab import deeprankab
from haddock.modules.scoring.deeprankab.deeprankab import DeeprankAbWrapper


def test_retrieve_scores(tmp_path):
    """Merged-antigen names map back to the model; no interface (`NA`) gives 0."""
    predictions = Path(tmp_path, DeeprankAbWrapper.PREDICTIONS_CSV)
    predictions.write_text(
        "pdb_id,predicted_dockq,HL_contact_flag,vdw_clash_flag\n"
        "model_1,0.612,ok,ok\n"
        "model_2_merged_ag,0.250,ok,potential_clash\n"
        "model_3,NA,ok,not_checked\n"
    )
    wrapper = DeeprankAbWrapper(
        models=["model_1.pdb", "model_2.pdb", "model_3.pdb"], ncores=1
    )

    assert wrapper._retrieve_scores(predictions) == {
        "model_1.pdb": 0.612,
        "model_2.pdb": 0.25,
        "model_3.pdb": 0.0,
    }

    wrapper.models.append("model_4.pdb")
    with pytest.raises(ValueError):
        wrapper._retrieve_scores(predictions)


def test_deeprankab_is_available_requires_x86_64_linux(monkeypatch):
    """The module must refuse to run outside x86-64 Linux."""
    pytest.importorskip("deeprank_ab")
    monkeypatch.setattr(deeprankab.platform, "system", lambda: "Darwin")
    monkeypatch.setattr(deeprankab.platform, "machine", lambda: "arm64")

    with pytest.raises(RuntimeError, match="x86-64 Linux"):
        deeprankab.deeprankab_is_available()
