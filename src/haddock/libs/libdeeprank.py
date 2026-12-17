"""Functionalities shared by the deeprank scoring modules."""

from pathlib import Path

from haddock.core.typing import Any, FilePath
from haddock.libs.libutil import parse_ncores


def run_deeprank_scoring(
    module: Any,
    wrapper_class: type,
    output_fname: FilePath,
    **wrapper_params: Any,
) -> None:
    """Score the models of the previous step with a deeprank wrapper.

    The wrapper is built with the model paths, the number of cores and
    `wrapper_params`, and its `run()` returns the predicted score per model
    path, written to `output_fname`.
    """
    # individualize=True: deeprank scores each model separately
    #  retrieve_models must return flat PDBFile
    models_to_use = module.previous_io.retrieve_models(individualize=True)
    model_paths = [Path(m.path, m.file_name) for m in models_to_use]

    # NOTE: deeprank has its own parallelization mechanism, so here we
    #  DO NOT use haddock's engine; `parse_ncores` is needed explicitly
    ncores = parse_ncores(module.params["ncores"])

    wrapper = wrapper_class(models=model_paths, ncores=ncores, **wrapper_params)
    scores: dict[str, float] = wrapper.run()

    # Deeprank predicts fnat or DockQ (higher is better), but the rest of
    # the pipeline expects lower scores to be better, so the sign is
    # flipped to match that convention.
    for model, model_path in zip(models_to_use, model_paths):
        model.score = -scores[str(model_path)]

    # Pass the models ahead
    module.output_models = models_to_use

    # Generate a tsv file containing the computed scores
    module.log(f"Saving output to {output_fname}")
    module.output(output_fname)

    module.export_io_models()


def scores_per_model(
    models: list[FilePath],
    predictions: dict[str, str],
    source: FilePath,
) -> dict[str, float]:
    """Return the predicted score of each model.

    `predictions` maps the model names (input file names without extension)
    to the predicted values read from `source`. A model without prediction
    (`NA`, e.g. no interface contacts) gets a score of 0.
    """
    scores = {}
    for model in models:
        pdb_id = Path(model).stem
        if pdb_id not in predictions:
            raise ValueError(f"Model {model} not found in {source}.")
        value = predictions[pdb_id]
        scores[str(model)] = 0.0 if value == "NA" else float(value)
    return scores
