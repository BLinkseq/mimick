#"""
#    cumsum_to_ranges(values::Vector{Int64}) -> Vector{UnitRange{Int}}
#
#Shortcut method of finding fragment breakpoints. The first value of the `values` Vector
#is expected to be the molecule start point. The subsequent values (indicies 2+) are expected
#to be the lengths of the fragments that need breakpoints. This method will return sequential
#non-overlapping breakpoints.
#
#"""
#function cumsum_to_ranges(values::Vector{Int})::Vector{UnitRange{Int}}
#    cs = cumsum(values)
#    @inbounds begin
#        return [cs[i]+1:cs[i+1] for i in eachindex(cs)[begin:end-1]]
#    end
#end
"""
    seq_breakpoints!(molecule::ProcessedMolecule, lengths::Vector{Int})
Given a `ProcessedMolecule`, it's start:end interval in the `position` field,  and the `lengths` of the inserts, will
create random non-overlapping breakpoints. Mutates `molecule.breakpoints` in place.
"""
function seq_breakpoints!(molecule::ProcessedMolecule, lengths::Vector{Int})
    leeway = length(molecule.position) - sum(lengths)
    @assert leeway >= 0 "Intervals do not fit within range"
    cursor = first(molecule.position)
    remaining_leeway = leeway

    for (i, len) in enumerate(lengths)
        gap = rand(0:remaining_leeway)
        start = cursor + gap
        molecule.insert_breakpoints[i] = start:(start+len-1)
        cursor = start + len
        remaining_leeway -= gap
    end
    return
end

#"""
#    find_nonoverlapping_ranges!(molecule::ProcessedMolecule, lengths::Vector{Int}, max_attempts::Int)
#
#Given the molecule breakpoints in the `ProcessedMolecule` and the `lengths` of the inserts, will
#attempt (up to `max_attempts`) to randomly identify non-overlapping breakpoints. Mutates `molecule.breakpoints`
#in place.
#"""
#function find_nonoverlapping_ranges!(molecule::ProcessedMolecule, lengths::Vector{Int}, max_attempts::Int)
#    range_start = molecule.position.start
#    range_end = molecule.position.stop
#    range_size = range_end - range_start + 1
#    # find how much wiggle room there is
#    leeway = range_size - sum(lengths)
#    for i in lengths
#        last_possible = range_end - len
#
#        start_pos = rand(range_start:last_possible)
#        interval_attempt = start_pos:start_pos+len
#
#
#    end
#    # if the lengths are kinda close to the total molecule size, just use them sequentially and skip everything else
#    if sum(lengths) > range_size - 200
#        @inbounds molecule.read_breakpoints .= cumsum_to_ranges([range_start, lengths...])
#        return
#    end
#    occupied_intervals = Vector{UnitRange{Int}}(undef, length(lengths))
#    @inbounds for (i, len) in enumerate(lengths)
#        placed = false
#        attempts = 0
#        last_possible = range_end - len
#
#        while !placed && attempts < max_attempts
#            attempts += 1
#            start_pos = rand(range_start:last_possible)
#            interval_attempt = start_pos:start_pos+len
#            for _interval in occupied_intervals
#                !isempty(intersect(interval_attempt, _interval)) && continue
#            end
#            @inbounds occupied_intervals[i] = interval_attempt
#            placed = true
#        end
#        if !placed
#            println("Couldnt place $i")
#            return Vector{UnitRange{Int}}(undef, 1)
#            error("Could not place range of length $len after $max_attempts attempts")
#        end
#    end
#    @inbounds molecule.read_breakpoints .= occupied_intervals
#    return
#end

"""
    extract_sequences!(molecule::ProcessedMolecule, sequence::LongDNA{4}, r1_len::Int, r2_len::Union{Nothing,Int})

Given a `sequence`, a `ProcessedMolecule` containing breakpoints and read 1/read 2 lengths,
updates `molecule.read_sequences` and returns whether every read passed the N limit.
"""
function extract_sequences!(molecule::ProcessedMolecule, sequence::LongDNA{4}, r1_len::Int, r2_len::Union{Nothing,Int})
    r1_max_n = max_read_ns(r1_len)
    for (i, breakpoint) in enumerate(molecule.insert_breakpoints)
        R1 = circular_index_R2(sequence, first(breakpoint):(first(breakpoint) + r1_len - 1))
        count(==('N'), R1) <= r1_max_n || return false
        molecule.read_sequences.first[i] = R1
        if r2_len !== nothing
            R2 = circular_index_R1(sequence, (last(breakpoint) - r2_len + 1):last(breakpoint))
            count(==('N'), R2) <= max_read_ns(r2_len) || return false
            molecule.read_sequences.second[i] = R2
        end
    end
    return true
end

# Allow at most 5% N bases using the full read length.
max_read_ns(read_length::Int) = div(read_length, 20)

@inline function circular_index(seq::LongDNA{4}, range::UnitRange{Int})::LongDNA{4}
    n = length(seq)
    start = mod1(first(range), n)
    stop = start + length(range) - 1
    if stop > n
        return seq[start:end] * seq[begin:(stop - n)]
    end
    return seq[start:stop]
end

"""
    circular_index_R1(seq::LongDNA{4}, range::UnitRange{Int}) -> String

Circular indexing to account for end position overflow. Returns a DNA sequences as a String.
"""
@inline function circular_index_R1(seq::LongDNA{4}, range::UnitRange{Int})::String
    return string(circular_index(seq, range))
end

"""
    circular_index_R2(seq::LongDNA{4}, range::UnitRange{Int}) -> String

Circular indexing to account for end position overflow. Returns a reverse-complimented DNA
sequence as a String.
"""
@inline function circular_index_R2(seq::LongDNA{4}, range::UnitRange{Int})::String
    return string(reverse_complement!(circular_index(seq, range)))
end

# The continuous insert sampler needs positive space above the sum of its lower bounds.
min_insert_length(params::SimParams) = Int(params.insert_size.lower)
min_molecule_size(params::SimParams, n_frags::Int) = n_frags * min_insert_length(params) + 1

"""
    get_molecule_size(params::SimParams, seq_len::Int) -> Int

Given the length of a contig/interval and simulation parameters, randomly draws
a molecule length from a distribution and returns it as an `Int`.
When singletons are disabled, sample only lengths that can fit at least two inserts.
If the contig is shorter than the configured sampling lower bound, use the full contig.
"""
function get_molecule_size(params::SimParams, seq_len::Int)::Int
    min_frags = params.singletons == 0 ? 2 : 1
    minimum_size = min_molecule_size(params, min_frags)
    seq_len >= minimum_size ||
        throw(ArgumentError("A $seq_len bp contig needs at least $minimum_size bp to sample $min_frags insert(s)."))
    lower = max(params.lowerbound, minimum_size)
    if params.singletons == 0
        if lower >= seq_len
            return seq_len
        end
        # Conditioning the length draw is equivalent to discarding undersized draws and retrying.
        return trunc(Int, rand(truncated(params.molecule_length; lower=lower, upper=seq_len)))
    end
    molecule_length = seq_len + 1
    # make sure the molecule is not longer than the sequence
    # attempt getting a molecule size 30x before falling back to
    # the sequence length
    attempts = 0
    while (molecule_length > seq_len || molecule_length < lower) && attempts < 30
        attempts += 1
        molecule_length = rand(params.molecule_length)
    end
    molecule_length = min(max(molecule_length, lower), seq_len)
    #DEBUG
    #println(stderr, trunc(Int, molecule_length))
    return trunc(Int, molecule_length)
end

"""
    calculate_n_frags(params::SimParams, molsize::Int) -> Int

Draw the insert count for a molecule. Coverage below one targets the fraction
of the molecule spanned by inserts. Coverage of one or more targets a mean insert count.
The count is subject to the singleton setting and the molecule's capacity.
"""
function calculate_n_frags(params::SimParams, molsize::Int)::Int
    capacity = div(molsize - 1, min_insert_length(params))
    min_frags = params.singletons == 0 ? 2 : 1
    capacity >= min_frags ||
        throw(ArgumentError("A $molsize bp molecule cannot fit $min_frags sampled insert(s)."))

    if capacity == 1 || (params.singletons > 0 && rand() < params.singletons)
        return 1
    end

    target = params.molecule_coverage
    if target < 1
        target = target * molsize / params.mean_insert_size
    end
    if capacity == 2 || target <= 2
        return 2
    end

    # Every non-singleton starts with two inserts. Draw the remaining count so
    # the uncapped mean is the requested target, then enforce the molecule's capacity.
    extra = rand(Poisson(target - 2))
    #DEBUG
    #println(stderr, 2 + min(extra, capacity - 2))
    return 2 + min(extra, capacity - 2)
end

"""
    calculate_insert_sizes(params::SimParams, molsize::Int) -> Vector{Int}

Given simulation parameters and molecule size, calculates how many inserts
should be simulated (and their lengths) from the molecule. Returns a `Vector{Int}` of
fragment lengths.
"""
function calculate_insert_sizes(params::SimParams, molsize::Int)::Vector{Int}
    n_frags = calculate_n_frags(params, molsize)
    max_insert = Int(params.insert_size.upper)
    if n_frags <= div(molsize, max_insert)
        return trunc.(Int, rand(params.insert_size, n_frags))
    end

    # Reserve the minimum span of all remaining inserts before each draw.
    min_insert = min_insert_length(params)
    remaining = molsize
    insert_sizes = Vector{Int}(undef, n_frags)
    for i in eachindex(insert_sizes)
        upper = min(max_insert, remaining - (n_frags - i) * min_insert)
        draw = rand(truncated(params.insert_size; upper=upper))
        insert_sizes[i] = min(trunc(Int, draw), upper - 1)
        remaining -= insert_sizes[i]
    end
    shuffle!(insert_sizes)
    return insert_sizes
end

"""
    get_sequences(schema::Schema, params::SimParams, barcode::String, molecule_length::Int, fragments::Vector{Int})

Given a schema and parameters along with molecule length and number of reads, randomly generates
breakpoints for the molecule and the reads therein. Returns a `ProcessedMolecule`, which contains
all the necessary information to convert the sequences into barcoded FASTQ format.
"""
function get_sequences(schema::Schema, params::SimParams, barcode::String, molecule_length::Int, fragments::Vector{Int})::ProcessedMolecule
    n_frags = length(fragments)
    molecule = ProcessedMolecule(schema, barcode, n_frags; paired_end=params.length_R2 !== nothing)
    molecule.barcode = barcode
    seq_len = length(schema.sequence)
    last_start = params.circular ? seq_len : seq_len - molecule_length + 1
    for _ in 0:params.attempts
        start_pos = rand(1:last_start)
        molecule.position = start_pos:(start_pos + molecule_length - 1)
        seq_breakpoints!(molecule, fragments)
        if extract_sequences!(molecule, schema.sequence, params.length_R1, params.length_R2)
            return molecule
        end
    end
    error("After $(params.attempts + 1) attempts, unable to place reads with at most 5% Ns on contig $(schema.chrom).")
end
