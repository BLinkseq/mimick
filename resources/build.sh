#!/bin/bash
set -euo pipefail
# The package must live inside the depot, so the compiled cache survives conda relocating the prefix.
D="$PREFIX/share/mimick/depot"
APP="$D/dev/MimickLinkedReads"
mkdir -p "$D/dev" "$PREFIX/bin"
cp -r mimick/MimickLinkedReads.jl "$APP"
export JULIA_DEPOT_PATH="$D:"
# portable code, not tuned to the build machine's CPU
export JULIA_CPU_TARGET="generic"
"$PREFIX/bin/julia" --project="$APP" -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
rm -rf "$D/registries" "$D/logs"
install -m 755 "$RECIPE_DIR/mimick.sh" "$PREFIX/bin/mimick"
install -m 755 mimick/inventory.py "$PREFIX/bin/mimick_inventory"
