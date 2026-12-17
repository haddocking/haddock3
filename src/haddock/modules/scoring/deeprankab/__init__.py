"""DeepRank-Ab scoring module.

This module scores antibody-antigen complexes using DeepRank-Ab, a geometric
deep learning model that predicts the DockQ score of a model. The models are
ranked by their predicted DockQ.

The heavy, light and antigen chains are detected with ANARCI on the first
model and used for all models, unless they are given with `heavy_chain_id`,
`light_chain_id` and `antigen_chain_id`. An antibody whose heavy and light
domains are in one chain (as in HADDOCK models) is split before scoring.

The predicted DockQ of every model and its quality flags (heavy-light contacts
and van der Waals clashes) are written to `deeprankab_predictions.csv`.

For more details about this module, please `refer to the haddock3 user manual
<https://www.bonvinlab.org/haddock3-user-manual/modules/scoring.html>`_
"""

from pathlib import Path
from haddock.core.typing import FilePath, Any
from haddock.core.defaults import MODULE_DEFAULT_YAML

from haddock.libs.libdeeprank import run_deeprank_scoring
from haddock.modules.scoring import ScoringModule

from haddock.modules.scoring.deeprankab.deeprankab import (
    DeeprankAbWrapper,
    deeprankab_is_available,
)

RECIPE_PATH = Path(__file__).resolve().parent
DEFAULT_CONFIG = Path(RECIPE_PATH, MODULE_DEFAULT_YAML)


class HaddockModule(ScoringModule):
    """HADDOCK3 module to perform DeepRank-Ab scoring."""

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
        deeprankab_is_available()

    def _run(self) -> None:
        """Execute module."""
        # `run()` of the wrapper writes only the predictions csv in the step
        # folder, and returns the predicted DockQ per model. An empty chain
        # ID lets DeepRank-Ab detect the chain.
        run_deeprank_scoring(
            self,
            DeeprankAbWrapper,
            "deeprankab.tsv",
            heavy_chain_id=self.params["heavy_chain_id"] or None,
            light_chain_id=self.params["light_chain_id"] or None,
            antigen_chain_id=self.params["antigen_chain_id"] or None,
        )
