"""Test that the protein impropers have parameters (#1815)."""

import re
from pathlib import Path

from haddock import toppar_path


def test_protein_impropers_have_parameters():
    """Every intra-residue improper uses residue atoms and has a parameter."""
    param = Path(toppar_path, "protein-allhdg5-4.param").read_text().upper()
    impr = r"IMPR\w*\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)"
    known = set(re.findall(r"^[^!\n]*\b" + impr, param, re.M))
    top = Path(toppar_path, "protein-allhdg5-4.top").read_text()
    resi = re.findall(r"^\s*RESI\w*\s+(\w+)(.*?)^\s*END\b", top, re.M | re.S | re.I)
    missing = []
    for res, body in resi:
        body = body.upper()
        types = dict(re.findall(r"ATOM\s+(\S+)\s+TYPE\s*=\s*(\S+)", body))
        for names in re.findall(r"^\s*" + impr, body, re.M):
            imp = tuple(types.get(name, "?") for name in names)
            if imp not in known and imp[::-1] not in known:
                missing.append(f"{res} {' '.join(names)}")
    assert missing == []
