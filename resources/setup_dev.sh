#! /usr/bin/env bash

export PATH="$HOME/.julia/bin:$PATH"

julia -e 'using Pkg; Pkg.instantiate(); Pkg.update(); Pkg.Apps.develop(path="mimick/MimickLinkedReads.jl")'
