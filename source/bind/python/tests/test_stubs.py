import ast
from pathlib import Path

import pytest

_PACKAGE_DIR = Path(__file__).resolve().parents[1] / "cea"
_STUBS = sorted(_PACKAGE_DIR.rglob("*.pyi"))


@pytest.mark.parametrize("stub", _STUBS, ids=[str(stub.relative_to(_PACKAGE_DIR)) for stub in _STUBS])
def test_stub_files_are_valid_python(stub):
    # Stub files must be syntactically valid Python; a signature such as a
    # required parameter after a defaulted one makes type checkers reject
    # the whole stub.
    ast.parse(stub.read_text(encoding="utf-8"), filename=str(stub))
