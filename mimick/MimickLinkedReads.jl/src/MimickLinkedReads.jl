module MimickLinkedReads

using Base.Threads
using BioSequences
using BGZFLib
using CodecZlib
using Distributions
using FASTX
using Random
using VariantCallFormat
using ProgressMeter
using PrecompileTools

include("Structs.jl")
include("Barcodes.jl")
include("Common.jl")
include("FormatFASTQ.jl")
include("Breakpoints.jl")
include("ProcessFASTA.jl")
include("ProcessVariants.jl")
include("Main.jl")

export mimick

include("CLI.jl")

# entry point of the `mimick` app, `julia -m MimickLinkedReads`
function (@main)(ARGS)
    return CLI.run_cli(ARGS)
end

include("Workload.jl")

end
