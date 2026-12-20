#!/bin/bash
# Copy the driver directory into an empty working directory before running.
set -eu
cd "$(dirname "$0")"
A="$PWD"
export PATH="$A/tools/bin:$PATH" PYTHONPATH="$A/tools"
checkout() {
  if [[ ! -e "$1" ]]; then
    git init -q "$1"
    git -C "$1" fetch --depth=1 "https://github.com/$2.git" "$3"
    git -C "$1" checkout -q FETCH_HEAD
  fi
  [[ "$(git -C "$1" rev-parse HEAD)" == "$3" ]] || exit 1
  git -C "$1" diff --quiet HEAD --
}
checkout adOCCT mladenbanovic/adOCCT 34f1a770e32b71a4a36a82eee69b89b072203fbc
checkout CoDiPack SciCompKL/CoDiPack c25d5c19d8207a1a732cfff0f79ac04cbeef01d8
checkout googletest google/googletest 063de7e9578f82b369302001269680b4b1553359
uv pip install --target "$A/tools" cmake==3.31.10 ninja==1.13.2
cmake -S CoDiPack -B cbuild -G Ninja -DCMAKE_INSTALL_PREFIX="$A/codi"
cmake --install cbuild
cmake -S googletest -B gbuild -G Ninja -DBUILD_GMOCK=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build gbuild -j1
bash configure.sh
ninja -C build -j"${JOBS:-4}" TKBO TKPrim
bash driver.sh smoke
bash driver.sh all
bash driver.sh cone
