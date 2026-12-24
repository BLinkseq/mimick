"""
`index_fasta(fasta::String)`

## DEPRECATED
Delete an existing faidx (if present) and re-index the input fasta file.
Returns the name of the fasta index file.
"""
function index_fasta(fasta::String)::String
    if !isfile(fasta)
        error("$fasta was not found.")
    end
    fai = fasta * ".fai"
    if isfile(fai)
        rm(fai)
    end
    try
        faidx(fasta)
    catch y
        error("Failed to index $fasta, is it a properly formatted FASTA file? B/Gzipped FASTA are not supported.")
    end
    return fai
end

"""
    mask_N!(seq::LongDNA{4})

Replace instances of N with a random base. Mutates `seq` in place.
"""
function mask_N!(seq::LongDNA{4})
    for i in eachindex(seq)
        if seq[i] == DNA_N
            seq[i] = rand(ACGT)
        end
    end
    return nothing
end


"""
    has_usable_read_pair(seq, params, max_insert)

Check whether any single insert can place both reads within the N limit.
For each R1 window, track the rightmost usable R2 window reached so far.
"""
function has_usable_read_pair(seq::LongDNA{4}, params::SimParams, max_insert::Int)::Bool
    n = length(seq)
    r1, r2 = params.length_R1, params.length_R2::Int
    min_offset = Int(params.insert_size.lower) - r2
    max_offset = max_insert - r2
    max_n_r1, max_n_r2 = max_read_ns(r1), max_read_ns(r2)
    r1_ns = count(i -> seq[i] == DNA_N, 1:r1)
    r2_ns = count(i -> seq[i] == DNA_N, 1:r2)
    last_r1 = params.circular ? n : n - r1 + 1
    last_r2 = params.circular ? n + max_offset : n - r2 + 1
    r2_start = 1
    latest_usable_r2 = 0

    for r1_start in 1:last_r1
        if r1_ns <= max_n_r1
            rightmost_r2 = min(last_r2, r1_start + max_offset)
            while r2_start <= rightmost_r2
                if r2_ns <= max_n_r2
                    latest_usable_r2 = r2_start
                end
                if r2_start < last_r2
                    r2_ns += (seq[mod1(r2_start + r2, n)] == DNA_N) -
                        (seq[mod1(r2_start, n)] == DNA_N)
                end
                r2_start += 1
            end
            if latest_usable_r2 >= r1_start + min_offset
                return true
            end
        end
        if r1_start < last_r1
            r1_ns += (seq[mod1(r1_start + r1, n)] == DNA_N) -
                (seq[r1_start] == DNA_N)
        end
    end
    return false
end

# Scan R1 windows that leave room for the minimum number of inserts.
function has_usable_single_read(seq::LongDNA{4}, params::SimParams, min_fragments::Int)::Bool
    n = length(seq)
    r1 = params.length_R1
    min_insert = min_insert_length(params)
    last_start = params.circular ? n : n - min_insert + 1
    last_start_with_room_after = n - min_fragments * min_insert + 1
    first_start_with_room_before = (min_fragments - 1) * min_insert + 1
    max_ns = max_read_ns(r1)
    n_bases_N = count(i -> seq[i] == DNA_N, 1:r1)

    for start in 1:last_start
        if n_bases_N <= max_ns &&
           (params.circular || start <= last_start_with_room_after || start >= first_start_with_room_before)
            return true
        end
        if start < last_start
            n_bases_N += (seq[mod1(start + r1, n)] == DNA_N) - (seq[start] == DNA_N)
        end
    end
    return false
end

function validate_contig(seq::LongDNA{4}, n_bases_N::Int, params::SimParams, label::String)
    n = length(seq)
    min_insert = min_insert_length(params)
    min_fragments = params.singletons == 0 ? 2 : 1
    minimum_size = min_molecule_size(params, min_fragments)
    n >= minimum_size ||
        error("$label ($n bp) needs at least $minimum_size bp to sample $min_fragments insert(s) with a $min_insert bp minimum each.")

    # Reserve space for the other required insert before looking for a usable pair.
    remaining_insert_space = n - (min_fragments - 1) * min_insert

    # Clean contigs and contigs with very few Ns need no placement scan.
    r2 = params.length_R2
    shortest_read = min(params.length_R1, something(r2, params.length_R1))
    if n_bases_N > max_read_ns(shortest_read)
        if r2 === nothing
            has_usable_single_read(seq, params, min_fragments) ||
                error("$label ($n bp) has no permitted insert with at most 5% Ns in R1.")
        else
            max_usable_insert = min(remaining_insert_space, maximum(params.insert_size))
            has_usable_read_pair(seq, params, max_usable_insert) ||
                error("$label ($n bp) has no permitted insert with at most 5% Ns in each read.")
        end
    end
    return nothing
end

# Estimate mean per-molecule coverage from two average-sized inserts. The
# estimate uses continuous Gamma lengths before rounding to whole bases.
function estimate_two_insert_coverage(params::SimParams, contig_length::Int)::Float64
    span = 2 * params.mean_insert_size
    lower = min(max(params.lowerbound, min_molecule_size(params, 2)), contig_length)
    if lower == contig_length
        return min(1.0, span / contig_length)
    elseif span >= contig_length
        return 1.0
    end

    lengths = params.molecule_length
    shape, scale = Distributions.params(lengths)
    log_mass = Distributions.logdiffcdf(lengths, contig_length, lower)
    cutoff = max(Float64(lower), span)
    full_coverage = cutoff > lower ?
        exp(Distributions.logdiffcdf(lengths, cutoff, lower) - log_mass) : 0.0

    # Above the cutoff, dividing the Gamma density by length gives a
    # Gamma with shape α - 1, scaled by 1 / ((α - 1) * θ).
    inverse_lengths = Gamma(shape - 1, scale)
    log_inverse_mass = Distributions.logdiffcdf(inverse_lengths, contig_length, cutoff)
    partial_coverage = span * exp(log_inverse_mass - log_mass) / ((shape - 1) * scale)
    return clamp(full_coverage + partial_coverage, 0.0, 1.0)
end

function warn_molecule_coverage(schema::Dict{String,Schema}, params::SimParams; sample::AbstractString = "FASTA input")
    target = params.molecule_coverage
    (target < 1 && params.singletons == 0) || return nothing

    # Haplotypes of a contig differ little, so list each contig once, with its highest estimate.
    affected = Dict{String,Tuple{Int,Float64}}()
    for contig in values(schema)
        contig_length = length(contig.sequence)
        estimate = estimate_two_insert_coverage(params, contig_length)
        estimate > target || continue
        if estimate > last(get(affected, contig.chrom, (0, 0.0)))
            affected[contig.chrom] = (contig_length, estimate)
        end
    end
    isempty(affected) && return nothing

    target_percent = round(100 * target; sigdigits = 3)
    rows = [
        "  $name ($contig_length bp): $(round(100 * estimate; digits = 2))%"
        for (name, (contig_length, estimate)) in sort!(collect(affected); by = first)
    ]
    println(
        stderr,
        "Warning: $sample: $(length(rows)) contig(s) are too short for $target_percent% molecule coverage. ",
        "With singletons disabled, two inserts of $(trunc(Int, params.mean_insert_size)) bp ",
        "are estimated to cover more of their molecules:\n",
        join(rows, "\n"),
    )
    return nothing
end

required_coverage_bases(coverage::Real, effective_length::Int)::Int =
    ceil(Int, coverage * effective_length)

"""
`process_fasta(fasta::String, haplotype::Int, coverage::Float64; mask::Bool=false, params=nothing)`

Read an input fasta and return a Vector of `Schema` objects, one for each contig in the file.
Use `mask=true` to replace Ns with random bases. Pass `params` to check each contig for feasibility.
"""
function process_fasta(fasta::String, haplotype::Int, coverage::Float64; mask::Bool = false, params::Union{Nothing,SimParams} = nothing)::Vector{Schema}
    FASTAReader(safe_read(fasta), index=nothing, copy=false) do _fasta
        map(_fasta) do contig
            chrom = String(identifier(contig))
            seq = sequence(LongDNA{4}, contig)
            if mask
                mask_N!(seq)
            end
            n_bases_N = count(==(DNA_N), seq)
            if params !== nothing
                validate_contig(seq, n_bases_N, params, "Contig '$chrom' in '$fasta'")
            end
            effective_length = length(seq) - n_bases_N
            bases_required = required_coverage_bases(coverage, effective_length)
            Schema(haplotype, chrom, bases_required, seq)
        end
    end
end

"""
`setup_schema(fasta_files::Vector{String}, coverage::Union{Int,Float64}, mol_length::Int; mask::Bool=false)`
`setup_schema(fasta_file::String, coverage::Union{Int,Float64}, mol_length::Int; mask::Bool=false)`

Iterate through input `fasta_files` or `fasta_file` to return a `Dict` of `Schema`. If given
a single FASTA input, all Schema will have `.haplotype` set to `0`. If given a Vector of FASTA
files, will encode the haplotypes based on order provided, along with having the haplotype suffixing
the key with an underscore (e.g. `chr1_1 => Schema`, `chr1_2 => Schema`, etc.). `mol_length` is used
to check sequence length and output a notice about handling contigs smaller than specific mean molecule length.
Use `mask=true` to replace Ns in the fasta file(s) with random ATCG bases.
"""
setup_schema(fasta_file::String, coverage::Union{Int,Float64}, mol_length::Int; kwargs...) =
    setup_schema(String[fasta_file], coverage, mol_length; kwargs...)

function setup_schema(fasta_files::Vector{String}, coverage::Union{Int,Float64}, mol_length::Int; mask::Bool=false, params::Union{Nothing,SimParams}=nothing)::Dict{String,Schema}
    d = Dict{String,Schema}()
    @inbounds for (i, j) in enumerate(fasta_files)
        schemas = process_fasta(j, i, Float64(coverage); mask=mask, params=params)
        @simd for _schema in schemas
            d[join([_schema.chrom, _schema.haplotype], "_")] = _schema
        end
    end
    for i in values(d)
        if i.sequence.len <= mol_length
            @info "Contigs with lengths <= $mol_length (mean molecule length) will likely result in molecules that span the entire contig."
            break
        end
    end
    return d
end
