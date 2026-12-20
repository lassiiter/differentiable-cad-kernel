#!/bin/bash
set -eu
cd "$(dirname "$0")"
lib="$PWD/build/lin64/gcc/lib"
cc=(g++ -std=gnu++17 -O2 -DNDEBUG -DNo_Exception -DHAVE_CODIPACK -DCODIPACK_REVERSE_MODE -DOCC_CONVERT_SIGNALS -Ibuild/include/opencascade -isystem codi/include)
link=(-L"$lib" "-Wl,-rpath,$lib" -lTKG3d -lTKG2d -lTKMath -lTKernel)
case "${1:-all}" in
  smoke) "${cc[@]}" -Igoogletest/googletest/include adOCCT/tests-ad/src/bspline_curve.cpp "${link[@]}" -Lgbuild/lib -lgtest_main -lgtest -pthread -o smoke
    LD_LIBRARY_PATH="$lib" ./smoke ;;
  cone) "${cc[@]}" cone.cpp -lTKPrim -lTKTopAlgo -lTKGeomAlgo -lTKBRep -lTKGeomBase "${link[@]}" -o cone ;;
  object) "${cc[@]}" -Wall -c moments.cpp -o moments.o ;;
  all) bash driver.sh object
    "${cc[@]}" moments.o -lTKBO -lTKPrim -lTKShHealing -lTKTopAlgo -lTKGeomAlgo -lTKBRep -lTKGeomBase "${link[@]}" -o moments ;;
  *) exit 2;;
esac
