"""Integration test for the DeepRank-Ab scoring module."""

import shutil
import tempfile
from pathlib import Path

import pytest

from haddock.libs.libontology import PDBFile
from haddock.modules.scoring.deeprankab import DEFAULT_CONFIG as DEEPRANKAB_CONF
from haddock.modules.scoring.deeprankab import HaddockModule as DeeprankAbModule

from tests.conftest import has_deeprankab

# Antibody (chains H and L) - antigen (chain A) complex
COMPLEX = Path(
    Path(__file__).resolve().parents[1],
    "examples",
    "scoring",
    "data",
    "4g6m_nowater.pdb",
)


class MockPreviousIO:
    def __init__(self, path):
        self.path = path

    def retrieve_models(self, individualize=False):
        # DeepRank-Ab needs models with different names
        model_list = []
        for name in ("model_1.pdb", "model_2.pdb"):
            dst = Path(self.path, name)
            shutil.copy(COMPLEX, dst)
            model_list.append(PDBFile(file_name=str(dst), path=self.path))

        return model_list


@pytest.fixture
def deeprankab_module():
    with tempfile.TemporaryDirectory() as tmpdir:
        module = DeeprankAbModule(
            order=0,
            path=Path(tmpdir),
            init_params=DEEPRANKAB_CONF,
        )
        module.params["ncores"] = 1
        yield module


@has_deeprankab
def test_deeprankab_run(deeprankab_module, mocker):
    deeprankab_module.previous_io = MockPreviousIO(path=deeprankab_module.path)
    mocker.patch(
        "haddock.modules.BaseHaddockModule.export_io_models",
        return_value=None,
    )

    deeprankab_module.run()

    model1, model2 = deeprankab_module.output_models
    assert isinstance(model1.score, float)
    assert model1.score < 0
    # identical models get the same score
    assert model1.score == pytest.approx(model2.score)

    path = deeprankab_module.path
    assert Path(path, "deeprankab_predictions.csv").exists()
    assert not Path(path, "deeprankab_workspace").exists()
