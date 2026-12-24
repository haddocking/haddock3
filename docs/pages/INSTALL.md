# Installation

Create a virtual environment with Python3.10+

You can use Python's `venv` or `conda` depending on your choice.
Commands are provided below:

## with `venv`

```bash
python -m venv .venv
source .venv/bin/activate
```

## with `conda`

```bash
conda create -n haddock3 python=3.10
conda activate haddock3
```

```bash
pip install haddock3
```

## (Optional) Install MPI dependencies

```bash
pip install 'haddock3[mpi]'
```

> Instruction on how to use MPI with haddock3 are found in the [tutorials](https://www.bonvinlab.org/haddock3/tutorials/mpi.html)

## (Optional) Install notebooks dependencies

```bash
pip install 'haddock3[notebooks]'
```

## (Optional) Install deeprank dependencies

The `[deeprank]` scoring module needs `deeprank-gnn-esm`:

```bash
pip install 'haddock3[deeprank-gnn-esm]'
```

> Python must be built with `sqlite3` support (check with `python -c "import sqlite3"`).
> On a machine without GPU, install the CPU-only PyTorch first to avoid downloading the CUDA libraries (about 3 GB):
> `pip install torch --extra-index-url https://download.pytorch.org/whl/cpu`.
> At its first use, the ESM model (about 2.5 GB) is downloaded into `~/.cache/torch/hub/checkpoints`.

The `[deeprankab]` scoring module, for antibody-antigen complexes, needs `deeprank-ab` and runs only on x86-64 Linux:

```bash
pip install 'haddock3[deeprank-ab]'
```

> It uses the same ESM model as `deeprank-gnn-esm`, downloaded at its first use into the same folder.

## (Optional) Install image export dependencies

`haddock3-analyse` produces HTML plots. Exporting them as images (`--format png`, `pdf`, `svg`, ...) needs `kaleido` and Google Chrome or Chromium:

```bash
pip install 'kaleido>=1'
plotly_get_chrome   # only if neither Chrome nor Chromium is installed
```

## Troubleshooting the CNS executable

Depending on your architecture, the CNS executable coming with the `pip install` command (see above), might give errors because of some missing libraries.
In such a case you should recompile CNS (see the [`CNS.md`](CNS.md) file in the `docs` directory). Once you have tested your newly compiled executable you can place it in the install haddock3 version. For this do the following:

1. First get the location where haddock3 has been installed, e.g.:

```bash
> pip show haddock3
Name: haddock3
Version: 2024.10.0b7
Summary: HADDOCK3
Home-page:
Author:
Author-email: BonvinLab <bonvinlab.support@uu.nl>
License: Apache License 2.0
Location: /home/testuser/.venv/lib/python3.10/site-packages
...
```

2. Replace the executable for your architecture (`x86_64-linux.bin`, `aarch64-linux.bin`, `x86_64-darwin.bin` or
   `arm64-darwin.bin`) in the haddock3 installation:

```bash
> cp <my-cns-binary> /home/testuser/.venv/lib/python3.10/site-packages/haddock/cns/bin/x86_64-linux.bin
```

If haddock3 has no executable for your architecture, set instead the `CNS_EXEC` environment variable to the path of
your executable (see [`CNS.md`](CNS.md)). `CNS_EXEC` is not used when an executable for the architecture is present.

## (Optional) Install web service dependencies if you intend to run HADDOCK3 restraints web service

To run the restraints web service you must have the following dependencies installed in the `(haddock3)` python environment:

```bash
pip install uvicorn fastapi
```

Information on the restraints web service can be found [here](https://github.com/haddocking/haddock3/blob/main/src/haddock/clis/restraints/webservice.py).

## Installing third-party packages

HADDOCK3 can integrate third-party software in its workflows.
We are not responsible for the proper installation of such packages, but
we help you install them. Below, you will find a list of all third-party
packages HADDOCK3 can use and guidelines for their proper installation.

### `lightdock` (outdated)

To install [lightdock](https://github.com/lightdock/lightdock) follow
the instructions on the project's website. Remember to install it under
the same Python environment you created for HADDOCK3. If you have any
doubts, please let us know.

## `openmm`

The use of the openmm module requires the installation of both OpenMM and pdbfixer.

### In venv

The venv installation instruction uses `pip` and requires a python version >=3.10.

```bash
# Create a new virtual env
python3.12 -m venv hd3-openmm
source hd3-openmm/bin/activate
# Install haddock3
pip install .
# Install OpenMM
pip install openmm==8.2.0
# Install openmm - pdbfixer
pip install https://github.com/openmm/pdbfixer/archive/refs/tags/v1.10.tar.gz
```

### In conda

The Conda installation instructions are using conda-forge to retrieve packages and requires a python3 version between 3.10 and 3.13.

```bash
conda create -n hd3-p310-openmm python=3.10
# Activate the haddock3 env
conda activate hd3-p310-openmm
# Install haddock3
pip install haddock3
# libstdxx must be installed, maybe already present in your system
conda install -c conda-forge libstdcxx-ng
# Install OpenMM and related tools/binaries
conda install -c conda-forge openmm==8.2.0 pdbfixer==1.10
```

OpenMM should automatically detect the fastest platform among those available
on your machine.

Please refer to the [official page](http://docs.openmm.org/latest/userguide/)
of the project for a full description of the installation procedure.
