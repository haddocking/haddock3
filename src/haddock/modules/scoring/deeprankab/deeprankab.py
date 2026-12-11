"""Wrapper around DeepRank-Ab for use as a HADDOCK3 scoring backend."""

import csv
import platform
import shutil
from pathlib import Path


def deeprankab_is_available() -> bool:
    """Check whether DeepRank-Ab's requirements are met."""
    try:
        import deeprank_ab  # type: ignore  # noqa: F401
    except ImportError as err:
        raise ImportError(
            "The `deeprankab` module requires the `deeprank_ab` package, "
            "which is not installed in your current environment."
        ) from err

    # DeepRank-Ab ships hmmscan and voronota as x86-64 Linux binaries
    if platform.system() != "Linux" or platform.machine() not in (
        "x86_64",
        "AMD64",
    ):
        raise RuntimeError(
            "The `deeprankab` module runs only on x86-64 Linux, not on "
            f"{platform.system()} {platform.machine()}."
        )

    return True


class DeeprankAbWrapper:
    """Run DeepRank-Ab on a set of models and collect predicted scores."""

    WORKSPACE = "deeprankab_workspace"
    PREDICTIONS_CSV = "deeprankab_predictions.csv"

    def __init__(
        self,
        models,
        ncores,
        heavy_chain_id=None,
        light_chain_id=None,
        antigen_chain_id=None,
    ):
        self.models = models
        self.ncores = ncores
        self.heavy_chain_id = heavy_chain_id
        self.light_chain_id = light_chain_id
        self.antigen_chain_id = antigen_chain_id

    def run(self) -> dict[str, float]:
        """Score all models and return the predicted DockQ per model.

        DeepRank-Ab writes its run (copies of the models, embeddings, graphs)
        in a workspace in the current directory. Only the predictions csv is
        kept, from where the scores are read; the workspace is removed.
        """
        # This import needs to be exactly here
        from deeprank_ab.main import run_predictions

        workspace = Path.cwd() / self.WORKSPACE
        csv_out = run_predictions(
            self.models,
            heavy_chain_id=self.heavy_chain_id,
            light_chain_id=self.light_chain_id,
            antigen_chain_id=self.antigen_chain_id,
            num_cores=self.ncores,
            output_dir=workspace,
        )
        predictions = Path.cwd() / self.PREDICTIONS_CSV
        shutil.copy(csv_out, predictions)
        shutil.rmtree(workspace)

        return self._retrieve_scores(predictions)

    def _retrieve_scores(self, predictions: Path) -> dict[str, float]:
        """Parse the output from DeepRank-Ab and return the score per model.

        DeepRank-Ab names each model after its input file name without
        extension, with a `_merged_ag` suffix when the chains of the antigen
        were merged into one. A model without antibody-antigen contacts has
        no prediction (`NA`) and gets a DockQ of 0.
        """
        with open(predictions) as f:
            dockq_by_pdb_id = {
                row["pdb_id"].removesuffix("_merged_ag"): row["predicted_dockq"]
                for row in csv.DictReader(f)
            }

        scores = {}
        for model in self.models:
            pdb_id = Path(model).stem
            if pdb_id not in dockq_by_pdb_id:
                raise ValueError(f"Model {model} not found in {predictions}.")
            dockq = dockq_by_pdb_id[pdb_id]
            scores[str(model)] = 0.0 if dockq == "NA" else float(dockq)
        return scores
