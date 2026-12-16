#!/bin/bash
# Check that a tagged source archive builds a wheel with the expected version.
set -euo pipefail

source_archive="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
expected_tag="$2"
archive_check_dir="$(mktemp -d)"
trap 'rm -rf "$archive_check_dir"' EXIT

python -m pip wheel --no-cache-dir --no-deps \
  --wheel-dir "$archive_check_dir" "$source_archive"

shopt -s nullglob
archive_wheels=("$archive_check_dir"/*.whl)
if [[ ${#archive_wheels[@]} != 1 ]]; then
  echo "Expected one wheel from $source_archive" >&2
  exit 1
fi

python - "${archive_wheels[0]}" "$expected_tag" <<'PY'
import sys
from email.parser import BytesParser
from pathlib import Path
from zipfile import ZipFile

from packaging.version import Version

wheel, tag = Path(sys.argv[1]), sys.argv[2]
with ZipFile(wheel) as archive:
    metadata_files = [name for name in archive.namelist()
                      if name.endswith('.dist-info/METADATA')]
    if len(metadata_files) != 1:
        raise SystemExit(f'Expected one METADATA file in {wheel}')
    metadata = BytesParser().parsebytes(archive.read(metadata_files[0]))
    actual = Version(metadata['Version'])
expected = Version(tag.removeprefix('v'))
if actual != expected:
    raise SystemExit(f'Source archive version {actual} does not match tag {tag}')
print(f'Source archive version {actual} matches tag {tag}')
PY
