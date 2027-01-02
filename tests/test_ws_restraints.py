from base64 import b64encode
import gzip
from pathlib import Path
from textwrap import dedent

from fastapi.testclient import TestClient
import pytest

from haddock.clis.restraints.webservice import app

from . import golden_data


@pytest.fixture
def example_pdb_file_gzipped_base64():
    file = Path(golden_data, "protprot_onechain.pdb")
    content = file.read_bytes()
    gzipped = gzip.compress(content)
    return b64encode(gzipped).decode()


@pytest.fixture
def client():
    return TestClient(app)


def test_calc_accessibility(client: TestClient, example_pdb_file_gzipped_base64: str):
    body = {
        "structure": example_pdb_file_gzipped_base64,
        "cutoff": 0.1,
    }
    response = client.post("/calc_accessibility", json=body)
    assert response.status_code == 200
    assert response.headers["content-type"] == "application/json"
    result = response.json()
    assert all(isinstance(i, int) for i in result["A"])
    assert len(result["A"]) == 118


def test_actpass_to_ambig(client: TestClient):
    body = {
        "active1": [
            1,
        ],
        "active2": [2],
        "passive1": [3],
        "passive2": [4],
        "segid1": "A",
        "segid2": "B",
    }
    response = client.post("/actpass_to_ambig", json=body)
    assert response.status_code == 200
    assert response.headers["content-type"].startswith("text/plain")
    expected = dedent(
        """\
        assign (resi 1 and segid A)
        (
               (resi 2 and segid B)
                or
               (resi 4 and segid B)
        ) 2.0 2.0 0.0

        assign (resi 2 and segid B)
        (
               (resi 1 and segid A)
                or
               (resi 3 and segid A)
        ) 2.0 2.0 0.0"""
    )
    assert response.text == expected


def test_passive_from_active(client: TestClient, example_pdb_file_gzipped_base64: str):
    body = {
        "structure": example_pdb_file_gzipped_base64,
        "active": [31, 32, 33],
        "chain": "A",
        "surface": [31, 32, 33, 34, 35, 36],
    }
    response = client.post("/passive_from_active", json=body)
    assert response.status_code == 200
    assert response.headers["content-type"] == "application/json"
    result = response.json()
    assert result == [34, 35, 36]


def test_restrain_bodies(client: TestClient, example_pdb_file_gzipped_base64: str):
    body = {"structure": example_pdb_file_gzipped_base64}
    response = client.post("/restrain_bodies", json=body)
    assert response.status_code == 200
    assert response.headers["content-type"].startswith("text/plain")
    assert "assign" in response.text


def test_validate_tbl(client: TestClient):
    content = "assign (resi 1 and segid A) (resi 2 and segid B) 2.0 2.0 0.0"
    gzipped = gzip.compress(content.encode())
    tbl = b64encode(gzipped).decode()
    body = {"tbl": tbl}
    response = client.post("/validate_tbl", json=body)
    assert response.status_code == 200
    assert "assign" in response.text


def test_preprocess_pdb(client: TestClient, example_pdb_file_gzipped_base64: str):
    body = {
        "structure": example_pdb_file_gzipped_base64,
        "from_chain": "A",
        "to_chain": "Z",
    }
    response = client.post("/preprocess_pdb", json=body)
    print(response.text)
    assert response.status_code == 200
    assert response.headers["content-type"].startswith("text/plain")
    assert "Z" in response.text


PREPROCESS_HETATM_PDB = dedent(
    """\
    ATOM      1  N   ALA A   1      11.104  13.207  10.000  1.00  0.00           N
    HETATM    2 SE   MSE A   2      12.000  14.000  10.000  1.00  0.00          SE
    HETATM    3  P   TPO A   3      13.000  15.000  10.000  1.00  0.00           P
    HETATM    3  O   HOH A 100      20.000  20.000  20.000  1.00  0.00           O
    HETATM    4 ZN    ZN A 200      30.000  30.000  30.000  1.00  0.00          ZN
    HETATM    5  C1  NAG A 300      40.000  40.000  40.000  1.00  0.00           C
    HETATM    6  C1  G39 A 400      50.000  50.000  50.000  1.00  0.00           C
    """
)


def _records(text):
    return [
        (line[:6].strip(), line[17:20].strip())
        for line in text.splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]


def test_preprocess_pdb_keep_hetatm(client: TestClient):
    structure = b64encode(gzip.compress(PREPROCESS_HETATM_PDB.encode())).decode()
    body = {"structure": structure, "from_chain": "A", "to_chain": "A"}
    response = client.post("/preprocess_pdb", json=body)
    assert response.status_code == 200
    # MSE -> ATOM MET, TPO -> ATOM TOP; bare ZN -> ZN2; water dropped; supported
    # NAG and unknown ligand G39 kept as HETATM (G39 goes to PRODRG)
    assert _records(response.text) == [
        ("ATOM", "ALA"),
        ("ATOM", "MET"),
        ("ATOM", "TOP"),
        ("HETATM", "ZN2"),
        ("HETATM", "NAG"),
        ("HETATM", "G39"),
    ]


def test_preprocess_pdb_keep_waters(client: TestClient):
    structure = b64encode(gzip.compress(PREPROCESS_HETATM_PDB.encode())).decode()
    body = {"structure": structure, "from_chain": "A", "to_chain": "A"}
    response = client.post("/preprocess_pdb", json=body | {"keep_waters": True})
    assert response.status_code == 200
    assert ("HETATM", "HOH") in _records(response.text)


def test_preprocess_pdb_drop_hetatm(client: TestClient):
    structure = b64encode(gzip.compress(PREPROCESS_HETATM_PDB.encode())).decode()
    body = {
        "structure": structure,
        "from_chain": "A",
        "to_chain": "A",
        "keep_hetatm": False,
    }
    response = client.post("/preprocess_pdb", json=body)
    assert response.status_code == 200
    # keep_hetatm=false drops every HETATM; modified residues kept as ATOM
    assert _records(response.text) == [
        ("ATOM", "ALA"),
        ("ATOM", "MET"),
        ("ATOM", "TOP"),
    ]


RESTRAIN_LIGAND_PDB = dedent(
    """\
    ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N
    ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00  0.00           C
    ATOM      3  C   ALA A   1       2.000   1.400   0.000  1.00  0.00           C
    ATOM      4  O   ALA A   1       3.200   1.600   0.000  1.00  0.00           O
    HETATM    5  C1  LIG A   2       2.000   2.000   2.000  1.00  0.00           C
    HETATM    6  O1  LIG A   2       3.000   2.500   2.500  1.00  0.00           O
    END
    """
)


def test_restrain_ligand(client: TestClient):
    structure = b64encode(gzip.compress(RESTRAIN_LIGAND_PDB.encode())).decode()
    body = {"structure": structure, "ligand_name": "LIG"}
    response = client.post("/restrain_ligand", json=body)
    assert response.status_code == 200
    assert response.headers["content-type"].startswith("text/plain")
    assert "assign" in response.text


def test_restrain_ligand_not_found(client: TestClient):
    structure = b64encode(gzip.compress(RESTRAIN_LIGAND_PDB.encode())).decode()
    body = {"structure": structure, "ligand_name": "XXX"}
    response = client.post("/restrain_ligand", json=body)
    assert response.status_code == 422
    assert "XXX" in response.text


def test_restrain_ligand_rejects_negative_params(client: TestClient):
    structure = b64encode(gzip.compress(RESTRAIN_LIGAND_PDB.encode())).decode()
    body = {"structure": structure, "ligand_name": "LIG", "deviation": -1}
    response = client.post("/restrain_ligand", json=body)
    assert response.status_code == 422


def test_restrain_ligand_rejects_malformed_structure(client: TestClient):
    body = {"structure": "not-base64-gzip!!", "ligand_name": "LIG"}
    response = client.post("/restrain_ligand", json=body)
    assert response.status_code == 422
