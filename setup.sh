#!/usr/bin/env bash
# Requires Python 3.13+, git, patch, and a C++17 compiler with OpenMP (e.g. g++).
set -euo pipefail
cd -- "$(dirname -- "$0")"
DEMO_ROOT="$PWD"
PHYSICELLPY_COMMIT=f1fec3bea5075b90f376b9586af32a965eed0dbf
"${DEMO_PYTHON:-python3}" -m venv .venv
export PATH="$DEMO_ROOT/.venv/bin:$PATH"
python -m pip install -r requirements.txt
mkdir -p .deps
if [ ! -d .deps/physicellpy/.git ]; then
    git clone https://github.com/rheiland/physicellpy.git .deps/physicellpy
fi
if [ "$(git -C .deps/physicellpy rev-parse HEAD)" != "$PHYSICELLPY_COMMIT" ]; then
    git -C .deps/physicellpy checkout --detach "$PHYSICELLPY_COMMIT"
fi
if git -C .deps/physicellpy apply --check "$DEMO_ROOT/normal-random.patch" 2>/dev/null; then
    git -C .deps/physicellpy apply "$DEMO_ROOT/normal-random.patch"
elif ! git -C .deps/physicellpy apply --reverse --check "$DEMO_ROOT/normal-random.patch"; then
    echo 'The native-random binding patch cannot be applied; inspect .deps/physicellpy.' >&2
    exit 1
fi
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -Dpybind11_DIR="$(python -m pybind11 --cmakedir)" \
    -DPython_EXECUTABLE="$DEMO_ROOT/.venv/bin/python"
cmake --build build --parallel "${DEMO_BUILD_JOBS:-2}"
cmake --install build --prefix "$(python -c 'import sysconfig; print(sysconfig.get_path("platlib"))')"
echo 'Ready. Run: .venv/bin/python compare.py'
