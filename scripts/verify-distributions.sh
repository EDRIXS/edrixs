#!/bin/bash
# Exercise the release wheel and a wheel rebuilt from the release sdist.
set -euo pipefail

repo_dir="$(cd "$(dirname "$0")/.." && pwd)"
artifact_dir="$(cd "$1" && pwd)"
artifact_test_dir="$(mktemp -d)"
trap 'rm -rf "$artifact_test_dir"' EXIT

shopt -s nullglob
wheels=("$artifact_dir"/*.whl)
sdists=("$artifact_dir"/*.tar.gz)
if [[ ${#wheels[@]} != 1 || ${#sdists[@]} != 1 ]]; then
  echo "Expected one wheel and one source distribution in $artifact_dir" >&2
  exit 1
fi

python -m twine check "${wheels[0]}" "${sdists[0]}"
mkdir -p "$artifact_test_dir/rebuilt" "$artifact_test_dir/tests"
python -m pip wheel --no-deps --wheel-dir "$artifact_test_dir/rebuilt" "${sdists[0]}"
rebuilt_wheels=("$artifact_test_dir"/rebuilt/*.whl)
if [[ ${#rebuilt_wheels[@]} != 1 ]]; then
  echo "Expected one wheel built from the source distribution" >&2
  exit 1
fi
python -m twine check "${rebuilt_wheels[0]}"

cp "$repo_dir/tests/conftest.py" "$repo_dir/tests/operator_factories.py" \
   "$repo_dir/tests/test_dense_backend.py" "$repo_dir/tests/test_scipy_backend.py" \
   "$repo_dir/tests/test_utils_extra.py" "$repo_dir/tests/test_petsc_backend.py" \
   "$artifact_test_dir/tests/"

for artifact_kind in wheel rebuilt; do
  if [[ "$artifact_kind" == wheel ]]; then
    artifact_wheel="${wheels[0]}"
  else
    artifact_wheel="${rebuilt_wheels[0]}"
  fi
  python -m venv "$artifact_test_dir/$artifact_kind"
  artifact_python="$artifact_test_dir/$artifact_kind/bin/python"
  "$artifact_python" -m pip install "$artifact_wheel" pytest
  "$artifact_python" -m pip check
  (
    cd "$artifact_test_dir"
    "$artifact_python" -I -c '
import os
import sysconfig
from importlib.metadata import version
from pathlib import Path
from packaging.version import Version
import edrixs

assert Path(edrixs.__file__).resolve().is_relative_to(Path(sysconfig.get_path("purelib")).resolve())
edrixs.get_atom_data("Ni", "3d", 8)
actual = version("edrixs")
if os.environ.get("GITHUB_EVENT_NAME") == "release":
    assert Version(actual) == Version(os.environ["GITHUB_REF_NAME"].removeprefix("v"))
print("Installed package:", edrixs.__file__, "version:", actual)
'
    "$artifact_python" -I -m pytest -q tests/test_dense_backend.py \
      tests/test_scipy_backend.py tests/test_utils_extra.py tests/test_petsc_backend.py
  )
  "$artifact_python" -I -c 'from importlib.metadata import version; print(version("edrixs"))' \
    > "$artifact_test_dir/$artifact_kind.version"
done

cmp "$artifact_test_dir/wheel.version" "$artifact_test_dir/rebuilt.version"
