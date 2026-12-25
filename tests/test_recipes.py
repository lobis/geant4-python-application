"""The examples in docs/RECIPES.md run as they are."""

from __future__ import annotations

import re
import warnings
from pathlib import Path

import pytest

RECIPES = Path(__file__).parents[1] / "docs" / "RECIPES.md"


def test_recipes(tmp_path, monkeypatch):
    if not RECIPES.exists():
        pytest.skip("the documentation is not here")
    monkeypatch.chdir(tmp_path)
    text = RECIPES.read_text(encoding="utf-8")
    # later blocks use the imports of earlier ones
    namespace = {"__name__": "recipes"}
    blocks = re.findall(r"(<!-- not run[^\n]*-->\n\n)?```python\n(.*?)```", text, re.S)
    assert len(blocks) > 12
    for skipped, code in blocks:
        if skipped:
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            exec(compile(code, "RECIPES.md", "exec"), namespace)
