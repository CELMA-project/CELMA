#!/usr/bin/env bash
# Build the CELMA model in the BOUT++ 5.2.0 image and run a short case.
#
# Run from anywhere inside a clone: ./tools/quickstart.sh
# CELMA_IMAGE names the image (default: the published one, which has an amd64
# and an arm64 build).
# The output lands in quickstart-output/ in the clone.
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/.."

IMAGE="${CELMA_IMAGE:-ghcr.io/celma-project/celma-env:bout-5.2.0}"
OUTPUT=quickstart-output

rm -rf "$OUTPUT"
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/work" -w /work "$IMAGE" bash -c '
  set -euo pipefail
  cmake -S . -B /tmp/build -G Ninja -DCMAKE_BUILD_TYPE=Release
  cmake --build /tmp/build --target celma
  mkdir quickstart-output
  cp celma/CSDXNyScan/BOUT.inp quickstart-output/
  (cd celma && ./celma -d ../quickstart-output \
    mesh:nx=12 mesh:ny=8 mesh:nz=32 nout=10 timestep=1e-2)'

test -s "$OUTPUT/BOUT.dmp.0.nc"
echo "Done: the output of the run is in $OUTPUT/ (BOUT.dmp.0.nc and BOUT.log.0)"
