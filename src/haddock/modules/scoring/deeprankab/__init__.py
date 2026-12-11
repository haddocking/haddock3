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

from haddock.libs.libontology import PDBFile
from haddock.libs.libutil import parse_ncores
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
        # individualize=True: DeepRank-Ab scores each model separately
        #  retrieve_models must return flat PDBFile
        models_to_use = self.previous_io.retrieve_models(individualize=True)
        model_paths = [Path(m.path, m.file_name) for m in models_to_use]

        # NOTE: DeepRank-Ab has its own parallelization mechanism, so here we
        #  DO NOT use haddock's engine; `parse_ncores` is needed explicitly
        ncores = parse_ncores(self.params["ncores"])

        # An empty chain ID lets DeepRank-Ab detect the chain
        deeprankab_wrapper = DeeprankAbWrapper(
            models=model_paths,
            ncores=ncores,
            heavy_chain_id=self.params["heavy_chain_id"] or None,
            light_chain_id=self.params["light_chain_id"] or None,
            antigen_chain_id=self.params["antigen_chain_id"] or None,
        )

        # `run()` writes only the predictions csv in the step folder, and
        # returns the predicted DockQ per model
        result_dic: dict[str, float] = deeprankab_wrapper.run()

        # DeepRank-Ab predicts DockQ (0 to 1, higher is better), but the rest
        # of the pipeline expects lower scores to be better, so the sign is
        # flipped to match that convention.
        for model, model_path in zip(models_to_use, model_paths):
            model.score = -result_dic[str(model_path)]

        # Pass the models ahead
        self.output_models: list[PDBFile] = models_to_use

        # Generate a tsv file containing the computed scores
        output_fname = "deeprankab.tsv"
        self.log(f"Saving output to {output_fname}")
        self.output(output_fname)

        self.export_io_models()
