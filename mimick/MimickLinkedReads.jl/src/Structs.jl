"""
    Mutation(position::Int, type::Symbol, nucleotides::String)

A convenience struct containing mutation information. This is used
for dispatch when modifying DNA sequences with a sample's variants.
The `type` can be either `:snp` or `:indel`.
"""
struct Mutation
    position::Int
    type::Symbol
    ref::String
    alt::String
end

function Base.show(io::IO, data::Mutation)
    println(io, "Mutation")
    println(io, "  position: $(data.position)")
    println(io, "  type: $(data.type)")
    println(io, "  ref: $(data.ref)")
    print(io, "  alt: $(data.alt)")
end

# Multiplying the Gamma density by insert length gives αθ times the density
# of Gamma(α + 1, θ). Integrate both densities over the allowed insert range.
function mean_insert_span(distribution::Gamma, lower::Int, upper::Int)
    shape, scale = Distributions.params(distribution)
    log_mass = Distributions.logdiffcdf(distribution, upper, lower)
    log_weighted_mass = Distributions.logdiffcdf(Gamma(shape + 1, scale), upper, lower)
    return clamp(shape * scale * exp(log_weighted_mass - log_mass), lower, upper)
end


struct InsertSize
    distribution::Distribution
    lower::Int
end

Base.rand(insertdist::InsertSize)::Int = insertdist.lower + rand(insertdist)
Base.minimum(d::InsertSize) = d.lower + minimum(d.distribution)
Base.maximum(d::InsertSize) = d.lower + maximum(d.distribution)


function draw_insert(d::InsertSize, cap::Int = maximum(d))::Int
    lo = minimum(d)
    cap >= lo || throw(ArgumentError("Insert cannot fit within $cap bp."))
    cap == lo && return lo
    cap >= maximum(d) && return d.lower + rand(d.distribution)
    return d.lower + rand(truncated(d.distribution; upper = cap - d.lower))
end

"""
    SimParams(output_dir, prefix...)
A Struct that holds all of the static parameters necessary for linked-read simulation, along with three
distributions that are sampled during simulation. The fields are:

    output_dir::String
    prefix::String
    mean_insert_size::Float64
    length_R1::Int
    length_R2::Union{Nothing,Int}
    lowerbound::Int
    molecule_coverage::Float64
    coverage_mode::Symbol
    singletons::Float64
    attempts::Int
    circular::Bool
    insert_size::Distribution
    n_molecules::Union{UnitRange{Int},Distribution}
    molecule_length::Distribution
"""
struct SimParams
    output_dir::String
    prefix::String
    mean_insert_size::Float64
    length_R1::Int
    length_R2::Union{Nothing, Int}
    lowerbound::Int
    molecule_coverage::Float64
    coverage_mode::Symbol
    singletons::Float64
    attempts::Int
    circular::Bool
    insert_size::InsertSize
    n_molecules::Union{UnitRange{Int}, Distribution}
    molecule_length::Distribution
    function SimParams(
        prefix,
        insert_mean,
        insert_range,
        length_R1,
        length_R2,
        n_molecules,
        molecule_length,
        molecule_coverage,
        singletons;
        circular::Bool = false,
        attempts::Int = 50,
        coverage_mode::Symbol = :bases,
    )
        _prefix = Base.Filesystem.basename(prefix)
        _outdir = Base.Filesystem.dirname(prefix)
        ## VALIDATIONS ##
        length_R1 > 0 && (length_R2 === nothing || length_R2 > 0) ||
            throw(ArgumentError("Read lengths must be positive."))
        length(insert_range) == 2 ||
            throw(ArgumentError("Provide a minimum and maximum insert size."))
        lower, upper = insert_range
        0 < lower < upper ||
            throw(ArgumentError("Insert bounds must be positive and increasing."))
        # Each sequenced end must fit within the insert. Paired reads may overlap.
        min_insert = max(lower, length_R1, something(length_R2, 0))
        min_insert < upper ||
            throw(ArgumentError(
                "Maximum insert size ($upper bp) must exceed the minimum usable insert size ($min_insert bp).",
            ))
        insert_mean > 0 || throw(ArgumentError("Mean insert size must be positive."))
        isfinite(molecule_coverage) && molecule_coverage > 0 ||
            throw(ArgumentError("Molecule coverage must be finite and positive."))
        coverage_mode in (:bases, :inserts) ||
            throw(ArgumentError("coverage_mode must be :bases or :inserts."))
        n_molecules != 0 || throw(ArgumentError("Molecules per barcode must be nonzero."))
        lower < insert_mean < upper && insert_mean >= min_insert ||
            throw(ArgumentError(
                "Mean insert size must be strictly between the insert bounds " *
                    "and at least the minimum usable insert size.",
            ))
        fake_std = trunc(Int, std([insert_mean, insert_range...]))
        if molecule_coverage < 1
            lowerbound = max(2000, trunc(Int, molecule_length * molecule_coverage * 0.25))
        else
            lowerbound = trunc(Int, molecule_coverage * (insert_mean + (0.75 * fake_std)))
        end
        # molecule size distributions
        α = 3.0 # SPREAD VALUE
        mol_len_dist = Gamma(α, molecule_length / α)
        #_exp = truncated(Exponential(molecule_length), lower = lowerbound)

        # number of molecules per barcode distribution
        if n_molecules > 0
            _nmol = truncated(
                Gamma(1.0, n_molecules / 1.0),
                lower = 1,
                upper = 2.5 * n_molecules,
            )
            #truncated(Exponential(n_molecules), lower = 1, upper = 2.5*n_molecules)
        else
            _nmol = abs(n_molecules):abs(n_molecules)
        end
        # insert size distribution
        if insert_mean == min_insert || insert_mean == upper
            # A mean at either bound requires a fixed insert size.
            insert_size = InsertSize(Binomial(0, 0.5), Int(insert_mean))
        else
            p = (insert_mean - min_insert) / (upper - min_insert)
            concentration = 1.0
            insert_size = InsertSize(
                BetaBinomial(
                    upper - min_insert,
                    concentration * p,
                    concentration * (1 - p),
                ),
                min_insert,
            )
        end
        return new(
            _outdir,
            _prefix,
            insert_mean,
            length_R1,
            length_R2,
            lowerbound,
            molecule_coverage,
            coverage_mode,
            singletons,
            attempts,
            circular,
            insert_size,
            _nmol,
            mol_len_dist,
        )
    end
end

"""
    SchemaTracker(bases_current::Int, bases_required::Int)
A mutable Struct used to keep track of the number of bases credited toward genomic coverage for a given Schema. Exclusively used
as a field in a Schema object.
"""
mutable struct SchemaTracker
    bases_current::Int
    bases_required::Int
end

function Base.show(io::IO, data::SchemaTracker)
    println(io, "SchemaTracker Object")
    println(io, "  Coverage Bases Required: ", data.bases_required)
    println(io, "  Coverage Bases Simulated: ", data.bases_current)
end

"""
    Schema(haplotype::Int, chrom::String, tracker::SchemaTracker, sequence::LongSequence{DNAAlphabet{4}})
A struct storing all the necessary information to simulate reads from a contig or contig interval
"""
struct Schema
    haplotype::Int
    chrom::String
    tracker::SchemaTracker
    sequence::LongSequence{DNAAlphabet{4}}
    function Schema(haplotype::Int, chrom::String, bases_required::Int, sequence::LongSequence{DNAAlphabet{4}})
        new(haplotype, chrom, SchemaTracker(0, bases_required), sequence)
    end
end

function Base.show(io::IO, data::Schema)
    println(io, "Simulation Schema")
    for i in fieldnames(Schema)
        val = getfield(data, i)
        if i == :tracker
            println(io, "  tracker::SchemaTracker")
            println(io, "    bases_required::Int64 ", data.tracker.bases_required)
            println(io, "    bases_current::Int64 ", data.tracker.bases_current)
        elseif i == :sequence
            println(io, "  $i::", typeof(val), " length $(length(val))")
        else
            println(io, "  $i::", typeof(val), " ", val)
        end
    end
end

"""
    ProcessedMolecule(haplotype, barcode, chrom, position, insert_breakpoints, read_sequences)
A mutable Struct that contains all the information of read simulation from a single molecule. Used
to generate formatted FASTQ records.
"""
mutable struct ProcessedMolecule
    haplotype::Int
    barcode::String
    chrom::String
    position::UnitRange{Int}
    insert_breakpoints::Vector{UnitRange{Int}}
    read_sequences::Pair{Vector{String}, Vector{String}}
end

function ProcessedMolecule(schema::Schema, barcode::String, n_fragments::Int; paired_end::Bool=true)
    R1 = Vector{String}(undef, n_fragments)
    R2 = paired_end ? Vector{String}(undef, n_fragments) : String[]
    return ProcessedMolecule(schema.haplotype, barcode, schema.chrom, 0:0,
                             Vector{UnitRange{Int}}(undef, n_fragments), R1 => R2)
end

function Base.show(io::IO, data::SimParams)
    println(io, "$(typeof(data)) Object")
    for i in fieldnames(typeof(data))
        val = getfield(data, i)
        if typeof(val) <: Distribution
            println(io, " $i: $(supertype(typeof(val)))")
        else
            println(io, " $i: $val")
        end
    end
end

function Base.show(io::IO, data::ProcessedMolecule)
    println(io, "$(typeof(data)) Object")
    println(io, "haplotype: ", data.haplotype)
    println(io, "barcode: ", data.barcode)
    println(io, "chrom: ", data.chrom)
    println(io, "position: ", data.position)
    #println(io, "insert_breakpoints: ", data.insert_breakpoints)
    println(io, "read_sequences: ")
    if isempty(data.read_sequences.second)
        for (read, breakpoint) in zip(data.read_sequences.first, data.insert_breakpoints)
            println(io, "  $(breakpoint.start):$(breakpoint.stop)  R1: ", first(read, 10), "…")
        end
        return
    end
    for (i, j, b) in zip(data.read_sequences.first, data.read_sequences.second, data.insert_breakpoints)
        println("  $(b.start):$(b.stop)  R1: $(i[1:10])…  R2: $(j[1:10])…")
    end
end