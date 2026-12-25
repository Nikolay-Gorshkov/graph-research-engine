#!/bin/sh
set -eu
cd "$(dirname "$0")"
if command -v uv >/dev/null 2>&1; then
  if [ ! -x .venv/bin/python ]; then uv venv --python 3.12 .venv; fi
  uv pip install --python .venv/bin/python -r requirements.lock
else
  if [ ! -x .venv/bin/python ]; then python3.12 -m venv .venv; fi
  .venv/bin/python -m pip install -r requirements.lock
fi
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 3
.venv/bin/python -m engine --version
