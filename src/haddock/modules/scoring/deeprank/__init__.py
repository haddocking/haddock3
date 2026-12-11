"""Deeprank scoring module.

This module scores complexes using deeprank-gnn-esm, a graph neural network
that predicts the fraction of native contacts (fnat) of an interface between
two chains. Every chain pair of a model is scored, and the model is ranked by
the mean (default) or minimum predicted fnat over its interfaces, or by the
predicted fnat of one chain pair (`score_type = "pair"`, with `chain_i` and
`chain_j`).

The predicted fnat of every interface is written to `GNN_esm_prediction.csv`
and the number of scored interfaces and their mean, standard deviation and
minimum fnat per model to `GNN_esm_prediction_summary.csv`.

For more details about this module, please `refer to the haddock3 user manual
<https://www.bonvinlab.org/haddock3-user-manual/modules/scoring.html>`_
"""

from pathlib import Path
from haddock.core.typing import FilePath, Any
from haddock.core.defaults import MODULE_DEFAULT_YAML

from haddock.libs.libdeeprank import run_deeprank_scoring
from haddock.modules.scoring import ScoringModule

from haddock.modules.scoring.deeprank.deeprank import (
    DeeprankWrapper,
    deeprank_is_available,
)

RECIPE_PATH = Path(__file__).resolve().parent
DEFAULT_CONFIG = Path(RECIPE_PATH, MODULE_DEFAULT_YAML)


class HaddockModule(ScoringModule):
    """HADDOCK3 module to perform deeprank-gnn-esm scoring."""

    name = RECIPE_PATH.name

    def __init__(
        self,
        order: int,
        path: Path,
        *ignore: Any,
        init_params: FilePath = DEFAULT_CONFIG,
        **everything: Any,
    ) -> None:
        super().__init__(order, path, init_params)

    @classmethod
    def confirm_installation(cls) -> None:
        """Confirm if the module is ready to use."""

        if not deeprank_is_available():
            raise Exception(
                "You are trying to use the `deeprank` module but it is not available, please check the installation instructions"
            )

        return

    def _run(self) -> None:
        """Execute module."""
        # `run()` of the wrapper writes only deeprank's csv files in the step
        # folder, and returns the predicted fnat per model
        run_deeprank_scoring(
            self,
            DeeprankWrapper,
            "deeprank.tsv",
            score_type=self.params["score_type"],
            chain_i=self.params["chain_i"],
            chain_j=self.params["chain_j"],
        )
