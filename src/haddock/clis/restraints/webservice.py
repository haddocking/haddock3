"""Webservice for the haddock3 restraints module.

Exposes the haddock3-restraints CLI subcommands as a RESTful webservice.
Also includes endpoint for PDB preprocessing.

Run with:

```shell
uvicorn --port 5000 haddock.clis.restraints.webservice:app
```

The Swagger UI is running at http://127.0.0.1:5000/docs .

To pass a PDB file in the JSON body of a request,
it needs to be gzipped and then base64 encoded.

A base64 encoded gzipped PDB file can made with:

```shell
cat examples/data/2oob.pdb | gzip | base64 -w 0 > 2oob.pdb.gz.base64
```

Background for PDB file handling:

To store a multiline string, like a pdb file,
in JSON we need to encode it in base64.
Base64 encoding make things 1.33 times bigger.
A pdb is text which can be compressed a lot.
To transfer less data we can compress the pdb
with gzip before base64 encoding.
For example the 2oob.pdb 74.8Kb becomes 101Kb when base64 encoded
while first gzip and then base64 encode it is 25.4Kb.
"""

import gzip
import io
import tempfile
from base64 import b64decode
from contextlib import redirect_stdout
from typing import Annotated

from fastapi import FastAPI, HTTPException, status
from fastapi.middleware.gzip import GZipMiddleware
from pdbtools.pdb_chain import alter_chain
from pdbtools.pdb_fixinsert import fix_insertions
from pdbtools.pdb_selaltloc import select_by_occupancy
from pdbtools.pdb_selchain import select_chain
from pdbtools.pdb_tidy import tidy_pdbfile
from pdbtools.pdb_keepcoord import keep_coordinates
from pydantic import BaseModel, Field
from starlette.responses import PlainTextResponse

from haddock.clis.restraints.calc_accessibility import (
    apply_cutoff,
    get_accessibility,
)
from haddock.clis.restraints.restrain_bodies import (
    restrain_bodies as restrain_bodies_raw,
)
from haddock.clis.restraints.restrain_ligand import (
    restrain_ligand as restrain_ligand_raw,
)
from haddock.core.supported_molecules import (
    supported_HETATM,
    supported_single_ions_elements,
    supported_solvents_resnames,
)
from haddock.gear.preprocessing import (
    add_charges_to_ions,
    convert_HETATM_to_ATOM,
    replace_MSE_to_MET,
    replace_TPO_to_TOP,
)
from haddock.libs.librestraints import (
    active_passive_to_ambig,
    check_parenthesis,
    passive_from_active_raw,
    validate_tbldata,
)


app = FastAPI()
app.add_middleware(GZipMiddleware, minimum_size=1000)


def unpacked_structure(
    structure: str,
) -> bytes:
    """Gunzips a base64 encoded string."""
    decoded = b64decode(structure)
    return gzip.decompress(decoded)


def unpacked_tbl(tbl: str) -> str:
    """Gunzips a base64 encoded tbl file contents."""
    return gzip.decompress(b64decode(tbl)).decode("utf-8")


Structure = Annotated[
    str,
    Field(
        description="The structure file as a base64 encoded gzipped string.",
        json_schema_extra=dict(
            contentMediaType="text/plain",
            contentEncoding="base64",
        ),
    ),
]


class PassiveFromActiveRequest(BaseModel):
    structure: Structure
    active: list[int] = Field(
        description="List of active restraints.", examples=[[1, 2, 3]]
    )
    chain: str = Field(default="A", description="The chain identifier.")
    surface: list[int] = Field(default=[], description="List of surface restraints.")
    radius: float = Field(default=6.5, description="The radius from active.")


@app.post("/passive_from_active", tags=["restraints"])
def calculate_passive_from_active(
    request: PassiveFromActiveRequest,
) -> list[int]:
    """Calculate active restraints to passive restraints."""
    structure = unpacked_structure(request.structure)

    with tempfile.NamedTemporaryFile() as structure_file:
        structure_file.write(structure)

        try:
            passive = passive_from_active_raw(
                structure=structure_file.name,
                active=request.active,
                chain_id=request.chain,
                surface=request.surface,
                radius=request.radius,
            )
            return passive
        except Exception as e:
            raise HTTPException(
                status_code=status.HTTP_422_UNPROCESSABLE_ENTITY, detail=str(e)
            ) from e


class ActPassToAmbigRequest(BaseModel):
    active1: list[int] = Field(
        description="List of active residues for the first model.", examples=[[1, 2, 3]]
    )
    active2: list[int] = Field(
        description="List of active residues for the second model.",
        examples=[[4, 5, 6]],
    )
    passive1: list[int] = Field(
        description="List of passive residues for the first model.",
        examples=[[7, 8, 9]],
    )
    passive2: list[int] = Field(
        description="List of passive residues for the second model.",
        examples=[[10, 11, 12]],
    )
    segid1: str = Field(default="A", description="Segid to use for the first model.")
    segid2: str = Field(default="B", description="Segid to use for the second model.")


@app.post("/actpass_to_ambig", response_class=PlainTextResponse, tags=["restraints"])
def calculate_actpass_to_ambig(
    request: ActPassToAmbigRequest,
) -> str:
    """Get the passive residues."""
    output = io.StringIO()
    with redirect_stdout(output):
        active_passive_to_ambig(
            active1=request.active1,
            passive1=request.passive1,
            active2=request.active2,
            passive2=request.passive2,
            segid1=request.segid1,
            segid2=request.segid2,
        )
    ambig = output.getvalue()
    return ambig.strip()


class RestrainBodiesRequest(BaseModel):
    structure: Structure
    exclude: list[str] = Field(
        default=[],
        description="Chains to exclude from the calculation.",
        examples=[["B"]],
    )


@app.post("/restrain_bodies", response_class=PlainTextResponse, tags=["restraints"])
def restrain_bodies(request: RestrainBodiesRequest) -> str:
    """Create distance restraints to lock several chains together."""
    structure = unpacked_structure(request.structure)
    with tempfile.NamedTemporaryFile() as structure_file:
        structure_file.write(structure)

        output = io.StringIO()
        with redirect_stdout(output):
            restrain_bodies_raw(
                structure=structure_file.name,
                exclude=request.exclude,
            )
        tbl = output.getvalue()
        return tbl.strip()


class RestrainLigandRequest(BaseModel):
    structure: Structure
    ligand_name: str = Field(
        description="Residue name of the ligand to restrain", examples=["G39"]
    )
    radius: float = Field(
        default=10.0,
        gt=0,
        description="Radius (Angstrom) for the neighbour search around the "
        "ligand centre of mass",
    )
    deviation: float = Field(
        default=1.0,
        ge=0,
        description="Allowed deviation from the measured distance",
    )
    max_restraints: int = Field(
        default=20, ge=1, description="Maximum number of restraints to return"
    )


@app.post("/restrain_ligand", response_class=PlainTextResponse, tags=["restraints"])
def restrain_ligand(request: RestrainLigandRequest) -> str:
    """Create unambiguous restraints to keep a ligand in place during refinement."""
    try:
        structure = unpacked_structure(request.structure)
    except Exception as err:
        raise HTTPException(
            status_code=status.HTTP_422_UNPROCESSABLE_ENTITY,
            detail=f"Could not decode structure: {err}",
        ) from err
    with tempfile.NamedTemporaryFile() as structure_file:
        structure_file.write(structure)
        structure_file.flush()
        try:
            tbl = restrain_ligand_raw(
                structure_file.name,
                request.ligand_name,
                radius=request.radius,
                deviation=request.deviation,
                max_restraints=request.max_restraints,
            )
        except ValueError as err:
            raise HTTPException(
                status_code=status.HTTP_422_UNPROCESSABLE_ENTITY,
                detail=str(err),
            ) from err
    return tbl.strip()


class CalcAccessibilityRequest(BaseModel):
    structure: Structure
    cutoff: float = Field(
        description="Relative cutoff for sidechain accessibility.", examples=[0.4]
    )


@app.post("/calc_accessibility", tags=["restraints"])
def calculate_accessibility(
    request: CalcAccessibilityRequest,
) -> dict[str, list[int]]:
    """Calculate the accessibility of the side chains and apply a cutoff."""
    structure = unpacked_structure(request.structure)

    with tempfile.NamedTemporaryFile() as structure_file:
        structure_file.write(structure)

        try:
            access_dic = get_accessibility(structure_file.name)
            # Filter residues based on accessibility cutoff
            result_dict = apply_cutoff(access_dic, request.cutoff)
            return result_dict
        except AssertionError as e:
            raise HTTPException(
                status_code=status.HTTP_422_UNPROCESSABLE_ENTITY, detail=str(e)
            ) from e


class ValidateTblRequest(BaseModel):
    tbl: Annotated[
        str,
        Field(
            description="The TBL file as base64 encoded gzipped string.",
            json_schema_extra=dict(
                contentMediaType="text/plain",
                contentEncoding="base64",
            ),
        ),
    ]
    pcs: bool = Field(
        default=False,
        description="Flag to indicate if the TBL file is in PCS mode.",
    )
    quick: bool = Field(
        default=False,
        description="Check global formatting before going line by line (opening/closing parenthesis and quotation marks.",
    )


@app.post("/validate_tbl", response_class=PlainTextResponse, tags=["restraints"])
def validate_tbl(
    request: ValidateTblRequest,
) -> str:
    tbl = unpacked_tbl(request.tbl)
    try:
        if request.quick:
            check_parenthesis(tbl)
        return validate_tbldata(tbl, request.pcs)
    except Exception as e:
        raise HTTPException(
            status_code=status.HTTP_422_UNPROCESSABLE_ENTITY, detail=str(e)
        ) from e


class PDBPreprocessRequest(BaseModel):
    structure: Structure
    from_chain: str = Field(description="Chains to keep", examples=["A"])
    to_chain: str = Field(description="New chain identifier", examples=["A"])
    keep_hetatm: bool = Field(
        description="Keep HETATM ligands (supported cofactors and unknown ligands "
        "for which HADDOCK3 generates parameters with PRODRG). Modified residues "
        "are always written as ATOM. Set to false to drop all HETATM, waters "
        "included.",
        examples=[True],
        default=True,
    )
    keep_waters: bool = Field(
        description="Keep the water molecules (HOH, WAT, TIP3, DOD). Other solvents "
        "are always removed.",
        examples=[False],
        default=False,
    )
    keepcoord: bool = Field(
        description="Remove all non-coordinate records", examples=[True], default=False
    )


# Waters are removed unless `keep_waters` is true. Bare ions (e.g. a PDB `ZN`) are mapped to their
#  HADDOCK3 residue (`ZN2`) by add_charges_to_ions; the ones that have no
#  HADDOCK3 residue for their charge stay bare and are removed. `U` and `I`
#  are nucleotides in the PDB, not ions, so they are kept.
DISCARDED_HETATM = set(supported_solvents_resnames) | (
    set(supported_single_ions_elements) - set(supported_HETATM) - {"U", "I"}
)
# `TIP` is `TIP3` in the three-letter residue name column
WATERS = {"HOH", "WAT", "TIP", "DOD"}


@app.post("/preprocess_pdb", response_class=PlainTextResponse, tags=["pdb"])
def preprocess_pdb(request: PDBPreprocessRequest) -> str:
    """Preprocess a PDB file.

    Runs the following [pdbtools](http://www.bonvinlab.org/pdb-tools/) pipeline:

    ```shell
    cat pdb | pdb_tidy -strict | pdb_selchain -<from_chain> | pdb_chain -<to_chain> | pdb_fixinsert | pdb_selaltloc | pdb_tidy -strict
    ```

    Modified residues are written as ``ATOM`` (``MSE`` becomes ``MET`` and
    ``TPO`` becomes ``TOP``) so they are kept as part of the chain. Bare ions
    get their HADDOCK3 residue (``ZN`` becomes ``ZN2``), or are removed if
    HADDOCK3 has no residue for their charge. Waters are removed, unless
    `keep_waters` is true, and other solvents are always removed. The remaining
    HETATM are kept when `keep_hetatm` is true (the default): supported groups
    use HADDOCK3's parameters and unknown ligands are handled by PRODRG.
    Set `keep_hetatm` to false to drop all HETATM.

    With `keepcoord` set to true, `pdb_keepcoord` drops all non-coordinate
    records.
    """
    structure = unpacked_structure(request.structure).decode("latin_1")
    lines = structure.splitlines()
    lines = list(tidy_pdbfile(lines, strict=True))
    lines = list(select_chain(lines, request.from_chain))
    lines = list(alter_chain(lines, request.to_chain))
    # Keep modified residues as part of the chain, map bare ions, and drop
    #  waters and the bare ions that are left
    lines = list(replace_MSE_to_MET(lines))
    lines = list(replace_TPO_to_TOP(lines))
    lines = list(add_charges_to_ions(lines))
    lines = list(convert_HETATM_to_ATOM(lines))
    discarded = DISCARDED_HETATM - WATERS if request.keep_waters else DISCARDED_HETATM
    lines = [
        line
        for line in lines
        if not (line.startswith("HETATM") and line[17:20].strip() in discarded)
    ]
    if not request.keep_hetatm:
        lines = [line for line in lines if not line.startswith("HETATM")]
    lines = list(fix_insertions(lines, []))
    if request.keepcoord:
        lines = list(keep_coordinates(lines))
    lines = list(select_by_occupancy(lines))
    lines = list(tidy_pdbfile(lines, strict=True))
    return "".join(lines)
