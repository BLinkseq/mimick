#!/bin/sh
prefix=$(dirname "$(dirname "$(readlink -f "$0")")")
depot="$prefix/share/mimick/depot"
export JULIA_DEPOT_PATH="$depot:"
export JULIA_LOAD_PATH="$depot/dev/MimickLinkedReads:@stdlib"
export JULIA_PKG_OFFLINE=true
exec "$prefix/bin/julia" --startup-file=no --threads=2 -m MimickLinkedReads "$@"
