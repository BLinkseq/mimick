function normalize_read_lengths(read_length::Vector{Int})
    isempty(read_length) && throw(ArgumentError("Provide at least one read length."))
    if length(read_length) > 2
        @info "More than two read lengths were provided. Using the first two."
        return read_length[1:2]
    end
    return read_length
end

"""
    mimick(fasta::Vector{String}, format::String; kwargs...) -> Nothing

The wrapper function that simulates linked-reads in a given `format` for a single sample using the input Vector of `fasta` haplotypes.
Writes an R1 FASTQ and, in paired-end mode, an R2 FASTQ. The `format` is expected to be one of `"haplotagging"`, `"stlfr"`, `"tellseq"`, `"tenx"`, `"standard"`,
`"standard:haplotagging"`, `"standard:stlfr"`

## Keyword Arguments
- prefix: `String` of the output file prefix, can be in the form of `path/to/dir/pref` (default: `simulated/SIM`)
- coverage: `Int` or `Float` of desired genomic depth (default: `30`)
- coverage_mode: `:bases` to count sequenced bases or `:inserts` to count full insert spans (default: `:bases`)
- n_molecules: `Int` of the average number of molecules per barcode. A negative number will be fixed for that amount (e.g. `-1` = "exactly one molecules per barcode", default: `2`)
- mol_coverage: `Float64` below one for the mean fraction of the molecule spanned by inserts, or one or more for the mean insert count per non-singleton molecule (default: `0.2`)
- mol_length: `Int` of average molecule length, in bp (default: `80000`)
- insert_length: `Vector{Int}` of min,mean,max insert/fragment lengths from which sequences are generated (default: `[300,400,1200]`)
- read_length: `Vector{Int}` of read lengths in bp. Use [R1] for single-end or [R1,R2] for paired-end (default: `[150,150]`)
- singletons: `Float64` if the proportion of barcodes that will have only one sequenced insert (default: `0.70`)
- circular: `Bool` of whether to treat input FASTA contigs as circular DNA when simulating molecules (default: `false`)
- attempts: `Int` of how many times to attempt creating a feasible molecule for a barcode before terminating with an error (default: `25`)
- seed: `Int` of seed for randomization. Numbers >=0 will set the seed to that value, whereas negative numbers ignore setting a seed (default: `-1`)
- mask: `Bool` replaces Ns with a random ATCG base in the input fasta file(s)
- quiet: `Bool` suppress progress bar if `true`
"""
function mimick(
    fasta::Vector{String},
    format::String;
    prefix::String = "simulated/SIM",
    coverage::Union{Int, Float64} = 30,
    coverage_mode::Symbol = :bases,
    n_molecules::Int = 2,
    mol_coverage::Float64 = 0.2,
    mol_length::Int64 = 80000,
    insert_length::Vector{Int} = [300,400,1200],
    read_length::Vector{Int} = [150, 150],
    singletons::Float64 = 0.7,
    circular::Bool = false,
    attempts::Int = 25,
    seed::Int = -1,
    mask::Bool = false,
    quiet::Bool = false,
)
    if seed >= 0
        Random.seed!(seed)
    end
    read_length = normalize_read_lengths(read_length)
    params = SimParams(
        prefix,
        insert_length[2],
        insert_length[[1, 3]],
        first(read_length),
        get(read_length, 2, nothing),
        n_molecules,
        mol_length,
        mol_coverage,
        singletons;
        circular = circular,
        attempts = attempts,
        coverage_mode = coverage_mode,
    )
    schema = setup_schema(fasta, coverage, mol_length; mask = mask, params = params)
    bc_fmt, fq_fmt = interperet_format(format)
    barcodes = setup_barcodes(bc_fmt)
    mkpath(dirname(prefix))
    filter!(is_incomplete, schema)
    total_coverage_bases = sum(
        contig -> contig.tracker.bases_required,
        values(schema);
        init = 0,
    )
    current_coverage_bases = 0
    progress = Progress(
        total_coverage_bases;
        dt = 0.25,
        barglyphs = BarGlyphs("[=> ]"),
        color = :yellow,
        enabled = !quiet,
    )
    R1 = BGZFWriter(open("$prefix.R1.fq.gz", "w"), n_workers = max(1, div(nthreads(), 2)))
    R2 = params.length_R2 === nothing ?
        nothing :
        BGZFWriter(
            open("$prefix.R2.fq.gz", "w"),
            n_workers = max(1, nthreads() - div(nthreads(), 2)),
        )
    while !isempty(schema)
        candidates = keys(schema)
        n_mol = get_n_molecules(params)
        molecule_targets = rand(candidates, n_mol)
        barcode = get_next!(barcodes)
        for target in molecule_targets
            contig = schema[target]
            # A contig can appear more than once in the sampled batch.
            is_incomplete(contig) || continue
            molsize = get_molecule_size(params, length(contig.sequence))
            frags = calculate_insert_sizes(params, molsize)
            molecule = get_sequences(contig, params, barcode, molsize, frags)
            write(R1, format_R1(fq_fmt, molecule))
            if R2 !== nothing
                write(R2, format_R2(fq_fmt, molecule))
            end
            new_bases = coverage_bases(params, frags)
            contig.tracker.bases_current += new_bases
            current_coverage_bases += new_bases
        end
        update!(progress, current_coverage_bases)
        filter!(is_incomplete, schema)
    end
    close(R1)
    R2 === nothing || close(R2)
end

"""
    mimick(fasta::String, vcf:String, format::String; kwargs...) -> Nothing

The wrapper function that simulates linked-reads in a given `format` for all the samples in `vcf`. There is a single `fasta` input file that each sample
will have converted into its haplotypes by applying the SNP and INDEL variants in `vcf`. Assumes phased genotypes. Writes an R1 FASTQ per sample and an R2 FASTQ in paired-end mode.

The `format` is expected to be one of `"haplotagging"`, `"stlfr"`, `"tellseq"`, `"tenx"`, `"standard"`, `"standard:haplotagging"`, `"standard:stlfr"`

## Keyword Arguments
- outdir: `String` of the output directory, can be in the form of `path/to/dir (default: `simulated/`)
- coverage: `Int` or `Float` of desired genomic depth (default: `30`)
- coverage_mode: `:bases` to count sequenced bases or `:inserts` to count full insert spans (default: `:bases`)
- n_molecules: `Int` of the average number of molecules per barcode. A negative number will be fixed for that amount (e.g. `-1` = "exactly one molecules per barcode", default: `2`)
- mol_coverage: `Float64` below one for the mean fraction of the molecule spanned by inserts, or one or more for the mean insert count per non-singleton molecule (default: `0.2`)
- mol_length: `Int` of average molecule length, in bp (default: `80000`)
- insert_length: `Vector{Int}` of min,mean,max insert/fragment lengths from which sequences are generated (default: `[300,400,1200]`)
- read_length: `Vector{Int}` of read lengths in bp. Use [R1] for single-end or [R1,R2] for paired-end (default: `[150,150]`)
- singletons: `Float64` if the proportion of barcodes that will have only one sequenced insert (default: `0.7`)
- circular: `Bool` of whether to treat input FASTA contigs as circular DNA when simulating molecules (default: `false`)
- attempts: `Int` of how many times to attempt creating a feasible molecule for a barcode before terminating with an error (default: `25`)
- seed: `Int` of seed for randomization. Numbers >=0 will set the seed to that value, whereas negative numbers ignore setting a seed (default: `-1`)
- mask: `Bool` replaces Ns with a random ATCG base in the input fasta file
- quiet: `Bool` suppress progress bar if `true`
"""
function mimick(fasta::String, vcf::String, format::String; outdir::String="simulated", coverage::Union{Int,Float64}=30, coverage_mode::Symbol=:bases, n_molecules::Int=2, mol_coverage::Float64=0.2, mol_length::Int64=80000, insert_length::Vector{Int}=[300, 400, 1200], read_length::Vector{Int}=[150, 150], singletons::Float64=0.70, circular::Bool=false, attempts::Int=25, seed::Int=-1, mask::Bool = false, quiet::Bool=false)
    if seed >= 0
        Random.seed!(seed)
    end
    read_length = normalize_read_lengths(read_length)
    params = SimParams(
        outdir,
        insert_length[2],
        insert_length[[1, 3]],
        first(read_length),
        get(read_length, 2, nothing),
        n_molecules,
        mol_length,
        mol_coverage,
        singletons;
        circular = circular,
        attempts = attempts,
        coverage_mode = coverage_mode,
    )
    # Validate the simulated haplotypes after applying variants to the reference.
    master_schema = setup_schema(fasta, coverage, mol_length; mask=mask)
    bc_fmt, fq_fmt = interperet_format(format)
    fmt = :VCF
    if endswith(lowercase(vcf), "bcf")
        error("BCF file type is not yet supported")
        #fmt = :BCF
    end
    samplenames = get_samples(vcf, fmt)
    mkpath(outdir)
    progress = Progress(length(samplenames), barglyphs=BarGlyphs("[=> ]"), color=:magenta, enabled=!quiet)
    Threads.@threads for idx in eachindex(samplenames)
        outprefix = joinpath(outdir, samplenames[idx])
        barcodes = setup_barcodes(bc_fmt)
        variants = get_sample_variants(vcf, fmt, idx)
        schema = build_sample_schema(master_schema, variants, coverage, params, samplenames[idx])
        filter!(is_incomplete, schema)
        # variants are no longer needed, free it up
        variants = nothing
        R1 = SyncBGZFWriter(open("$outprefix.R1.fq.gz", "w"))
        R2 = params.length_R2 === nothing ? nothing :
            SyncBGZFWriter(open("$outprefix.R2.fq.gz", "w"))
        while !isempty(schema)
            candidates = keys(schema)
            n_mol = get_n_molecules(params)
            molecule_targets = rand(candidates, n_mol)
            barcode = get_next!(barcodes)
            for target in molecule_targets
                contig = schema[target]
                is_incomplete(contig) || continue
                molsize = get_molecule_size(params, length(contig.sequence))
                frags = calculate_insert_sizes(params, molsize)
                molecule = get_sequences(contig, params, barcode, molsize, frags)
                write(R1, format_R1(fq_fmt, molecule))
                if R2 !== nothing
                    write(R2, format_R2(fq_fmt, molecule))
                end
                contig.tracker.bases_current += coverage_bases(params, frags)
            end
            filter!(is_incomplete, schema)
        end
        close(R1)
        R2 === nothing || close(R2)
        next!(progress)
    end
end
