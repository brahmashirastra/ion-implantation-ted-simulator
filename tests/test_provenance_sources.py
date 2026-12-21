"""Every source key the data files cite is listed in the PROVENANCE.md Sources table.

Keys come from the machine records (`data/provenance.yaml`, field `source.key`) and from the first word of each
`source:` field in the other data files. A key missing from the table means the table is out of date.
"""
import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
DATA = next((ROOT / "src").glob("*/data"))
KEY = re.compile(r"^[a-z][a-z_]*\d{4}[a-z_0-9]*$")


def _table_keys() -> set:
    text = (ROOT / "PROVENANCE.md").read_text(encoding="utf-8")
    block = text.split("## Sources\n", 1)[1].split("\n## ", 1)[0]
    return {m.group(1) for m in re.finditer(r"^\| ([a-z][a-z_0-9]*) \|", block, re.M)}


def _walk(node, out: set) -> None:
    if isinstance(node, dict):
        for k, v in node.items():
            if k == "key" and isinstance(v, str) and KEY.match(v):
                out.add(v)
            elif k == "source" and isinstance(v, str) and v.split() and KEY.match(v.split()[0]):
                out.add(v.split()[0])
            else:
                _walk(v, out)
    elif isinstance(node, list):
        for v in node:
            _walk(v, out)


def _data_keys() -> set:
    out = set()
    for f in sorted(DATA.rglob("*.yaml")):
        _walk(yaml.safe_load(f.read_text(encoding="utf-8")), out)
    return out


def test_sources_table_lists_every_data_key():
    keys = _data_keys()
    assert keys, "no source keys found in the data files"
    missing = sorted(keys - _table_keys())
    assert not missing, f"PROVENANCE.md Sources table lacks: {missing}"
