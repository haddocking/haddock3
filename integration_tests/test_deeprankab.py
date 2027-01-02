"""Integration test for the DeepRank-Ab scoring module."""

import shutil
from pathlib import Path

from haddock.libs.libontology import PDBFile
from haddock.modules.scoring.deeprankab import DEFAULT_CONFIG as DEEPRANKAB_CONF
from haddock.modules.scoring.deeprankab import HaddockModule as DeeprankAbModule

from integration_tests import EXAMPLE_DIR
from tests.conftest import has_deeprankab

# Antibody (chains H and L) - antigen (chain A) complex
COMPLEX = Path(EXAMPLE_DIR, "scoring", "data", "4g6m_nowater.pdb")


class MockPreviousIO:
    def __init__(self, path):
        self.path = path

    def retrieve_models(self, individualize=False):
        dst = Path(self.path, COMPLEX.name)
        shutil.copy(COMPLEX, dst)
        return [PDBFile(file_name=str(dst), path=self.path)]


@has_deeprankab
def test_deeprankab_run(tmp_path, mocker):
    module = DeeprankAbModule(order=0, path=tmp_path, init_params=DEEPRANKAB_CONF)
    module.params["ncores"] = 1
    module.previous_io = MockPreviousIO(path=tmp_path)
    mocker.patch(
        "haddock.modules.BaseHaddockModule.export_io_models",
        return_value=None,
    )

    module.run()

    (model,) = module.output_models
    assert model.score < 0
    assert Path(tmp_path, "deeprankab_predictions.csv").exists()
    # the DeepRank-Ab workspace is removed
    assert not [p for p in tmp_path.iterdir() if p.is_dir()]
