"""
    safe_read(filename::String)

Read in a file that might be b/gzipped. Returns an IO stream.
"""
function safe_read(filename::String)::IO
    if !isfile(filename)
        error("$filename does not exist.")
    end

    # --- Probe + open helper to avoid duplicating the close-on-error logic ---
    function probe_and_open(make_stream::Function)
        stream = make_stream()
        try
            readline(stream)
        catch
            close(stream)
            rethrow()
        end
        close(stream)
        return make_stream()  # fresh stream rewound to the start
    end

    # 1. Try Gzip
    try
        return probe_and_open(() -> GzipDecompressorStream(open(filename, "r")))
    catch e
        e isa CodecZlib.ZlibError || rethrow()
    end

    # 2. Try BGZip
    try
        return probe_and_open(() -> BGZFReader(open(filename, "r")))
    catch e
        e isa BGZFLib.BGZFError || rethrow()
    end

    # 3. Try plain (rethrow anything unexpected)
    return probe_and_open(() -> open(filename, "r"))
end

"""
    interperet_format(fmt::String) -> Tuple{Symbol,Symbol}

Given a `fmt` (format) string, interprets the barcode type and returns
a Tuple of the barcode format and output format style (e.g. `(:tellseq, :tellseq)`).
Accepts
- "haplotagging" -> `(:haplotagging, :haplotagging)`
- "stlfr" -> `(:stlfr, :stlfr)`
- "tellseq" -> `(:tellseq, :tellseq)`
- "tenx" -> `(:tenx, :tenx)`
- "standard" -> `(:tellseq, :standard)`
- "standard:haplotagging" -> `(:haplotagging, :standard)`
- "standard:stlfr" -> `(:stlfr, :standard)`
"""
function interperet_format(fmt::String)::Tuple{Symbol,Symbol}
    if occursin("standard", fmt)
        out_format = :standard
        if occursin("stlfr", fmt)
            barcode_format = :stlfr
        elseif occursin("haplotagging", fmt)
            barcode_format = :haplotagging
        else
            barcode_format = :tellseq
        end

    elseif fmt ∈ ["stlfr", "haplotagging", "tellseq", "tenx"]
        out_format = Symbol(fmt)
        barcode_format = Symbol(fmt)
    else
        error("Barcode format $fmt is not recognized as one of: haplotagging, stlfr, tellseq, tenx")
    end
    return (barcode_format, out_format)
end


# Each insert contributes its full span once in physical coverage mode.
function coverage_bases(params::SimParams, inserts::Vector{Int})::Int
    if params.coverage_mode === :inserts
        return sum(inserts)
    end
    return length(inserts) * (params.length_R1 + something(params.length_R2, 0))
end

is_incomplete(schema::Schema)::Bool = schema.tracker.bases_current < schema.tracker.bases_required
is_incomplete(entry::Pair{String,Schema})::Bool = is_incomplete(entry.second)

"""
    get_n_molecules(::SimParams) -> Int

Randomly sample a `Distribution` (or `UnitRange`) and return a rounded `Int`.
"""
@inline get_n_molecules(params::SimParams)::Int = get_n_molecules(params.n_molecules)
@inline get_n_molecules(dist::Distribution{Univariate,Continuous})::Int = trunc(Int, rand(dist))
@inline get_n_molecules(dist::UnitRange{Int})::Int = dist.start


function normalize_read_lengths(read_length::Vector{Int})
    isempty(read_length) && throw(ArgumentError("Provide at least one read length."))
    if length(read_length) > 2
        @info "More than two read lengths were provided. Using the first two."
        return read_length[1:2]
    end
    return read_length
end