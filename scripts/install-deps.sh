#!/bin/bash
set -euo pipefail
python -m pip install --upgrade pip build
python -m pip install -r requirements-dev.txt
python -m build
python -m pip install --force-reinstall --no-deps dist/*.whl
