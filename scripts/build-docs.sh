#!/bin/bash

set -euo pipefail

if [[ "${EDRIXS_DOCS_RERUN_EXAMPLES:-0}" == "1" ]]; then
  set -- -D sphinx_gallery_conf.run_stale_examples=True
else
  set --
fi

sphinx-build -E -n -W --keep-going -b html "$@" docs/source docs/build/html
