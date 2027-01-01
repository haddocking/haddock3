"""Integration test for the gdock sampling module."""

import shutil
import tempfile
from pathlib import Path

import pytest

from haddock.libs import libpdb
from haddock.libs.libontology import PDBFile
from haddock.modules.sampling.gdock import DEFAULT_CONFIG as GDOCK_CONF
from haddock.modules.sampling.gdock import HaddockModule as GdockModule

from integration_tests import GOLDEN_DATA, has_gdock


class MockPreviousIO:
    def __init__(self, path):
        self.path = path

    def retrieve_models(self, individualize=False, crossdock=False):
        src = GOLDEN_DATA / "protprot_complex_1.pdb"
        dst = Path(self.path, src.name)
        shutil.copy(src, dst)
        chain_pdbs = [Path(m).resolve() for m in libpdb.split_by_chain(dst)]
        receptor = next(m for m in chain_pdbs if m.stem.endswith("_A"))
        ligand = next(m for m in chain_pdbs if m.stem.endswith("_B"))
        return [
            (
                PDBFile(file_name=receptor.name, path=self.path),
                PDBFile(file_name=ligand.name, path=self.path),
            )
        ]


@pytest.fixture
def gdock_module():
    with tempfile.TemporaryDirectory() as tmpdir:
        module = GdockModule(
            order=0,
            path=Path(tmpdir),
            initial_params=GDOCK_CONF,
        )
        module.params["receptor_chains"] = "A"
        module.params["ligand_chains"] = "B"
        module.params["max_generations"] = 2
        module.params["seed"] = 1
        module.params["sampling"] = 2
        yield module


@has_gdock
def test_gdock_run(gdock_module, mocker):
    gdock_module.previous_io = MockPreviousIO(path=gdock_module.path)
    mocker.patch(
        "haddock.modules.BaseHaddockModule.export_io_models",
        return_value=None,
    )

    gdock_module.run()

    assert len(gdock_module.output_models) == gdock_module.params["sampling"]

    for model in gdock_module.output_models:
        assert model.score is not None
        assert isinstance(model.score, float)
        assert model.unw_energies is not None
        for key in ("vdw", "elec", "desolv", "air"):
            assert key in model.unw_energies

        model_path = Path(model.path, model.file_name)
        assert model_path.exists()
        content = model_path.read_text()
        assert "ATOM" in content


class FakeGdockWrapper:
    def __init__(self, **kwargs):
        self.result = {"generationsRun": 1, "models": [{}]}

    def run(self):
        pass

    def save_models(self, directory, prefix):
        file_name = f"{prefix}_1.pdb"
        Path(directory, file_name).write_text(
            "ATOM      1  CA  ALA A   1       0.0   0.0   0.0  1.0  0.0           C\n"
        )
        return [
            {
                "file_name": file_name,
                "fitness": 1.0,
                "vdw": 0.0,
                "elec": 0.0,
                "desolv": 0.0,
                "air": 0.0,
            }
        ]


class MockPreviousIORelative:
    def __init__(self, path):
        self.path = path

    def retrieve_models(self, individualize=False, crossdock=False):
        receptor = self.path / "receptor.pdb"
        ligand = self.path / "ligand.pdb"
        shutil.copy(GOLDEN_DATA / "2oob_A.pdb", receptor)
        shutil.copy(GOLDEN_DATA / "2oob_B.pdb", ligand)
        return [
            (
                PDBFile(file_name=receptor.name, path=self.path),
                PDBFile(file_name=ligand.name, path=self.path),
            )
        ]


def test_gdock_run_with_relative_module_path(tmp_path, monkeypatch, mocker):
    """Test output paths when the module runs from a workflow step directory."""
    monkeypatch.chdir(tmp_path)
    module_path = Path("1_gdock")
    module_path.mkdir()
    input_path = tmp_path / "input"
    input_path.mkdir()

    module = GdockModule(
        order=1,
        path=module_path,
        initial_params=GDOCK_CONF,
    )
    module.params["max_generations"] = 2
    module.params["seed"] = 1
    module.params["sampling"] = 1
    module.previous_io = MockPreviousIORelative(path=input_path)
    mocker.patch(
        "haddock.modules.sampling.gdock.GdockWrapper",
        FakeGdockWrapper,
    )
    mocker.patch(
        "haddock.modules.BaseHaddockModule.export_io_models",
        return_value=None,
    )

    module.run()

    assert len(module.output_models) == 1
    assert Path(module.output_models[0].path) == module_path.resolve()
    assert Path(
        module.output_models[0].path, module.output_models[0].file_name
    ).exists()
