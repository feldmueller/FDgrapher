#!/usr/bin/env bash
# Build and install the gensim fork required by TWEC with working C extensions.
#
# Installing the fork directly from git silently falls back to pure Python
# (about 1000x slower training): its pre-generated C files do not compile
# against Python 3.9 / numpy >= 1.26. This script regenerates them with
# Cython 3 (keeping the old implicit noexcept behaviour, otherwise every
# word update re-acquires the GIL) and builds against numpy 1.26.4.
#
# Usage, inside a Python 3.9 environment: scripts/install_gensim_fork.sh [python]
set -euo pipefail

PYTHON=${1:-python}
COMMIT=775f91d94327dcc01526117d4ffea6095f3217d7
BUILD=$(mktemp -d)
trap 'rm -rf "$BUILD"' EXIT

"$PYTHON" -m pip install "Cython==3.0.9" "numpy==1.26.4" "scipy==1.12.0" "smart-open<7" setuptools wheel
git clone -q https://github.com/valedica/gensim.git "$BUILD/gensim"
git -C "$BUILD/gensim" checkout -q "$COMMIT"

cd "$BUILD/gensim"
for pyx in $(find gensim -name "*.pyx"); do
  case "$pyx" in
    *_corpusfile.pyx) out="${pyx%.pyx}.cpp"; cplus=--cplus ;;
    *) out="${pyx%.pyx}.c"; cplus= ;;
  esac
  "$PYTHON" -m cython -2 $cplus -X legacy_implicit_noexcept=True -I gensim/models "$pyx" -o "$out" 2>/dev/null
done
"$PYTHON" -m pip install --no-build-isolation .

"$PYTHON" -c "from gensim.models import word2vec; assert word2vec.FAST_VERSION >= 0, 'C extensions missing'; print('gensim fork installed with C extensions')"
