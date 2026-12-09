"""
    get_ploidy(vcf::String, :VCF) ->Tuple(contigs, ploidy)
    get_ploidy(bcf::String, :BCF) ->Tuple(contigs, ploidy)

Parse a BCF/VCf file and determine the ploidy from the genotype of the first sample at the first variant.
Returns a 2-Tuple of a Vector of contig names and the ploidy.
"""
get_ploidy_and_contigs(vcf::String, fmt::Symbol) = get_ploidy_and_contigs(vcf, Val(fmt))

function get_ploidy_and_contigs(vcf::String, ::Val{:VCF})::Tuple{Vector{String}, Int}
    reader = VCF.Reader(safe_read(vcf)) do reader
        _header = header(reader)
        X = findall(i -> metainfotag(_header.metainfo[i]) == "contig", 1:length(_header))
        contigs = [_header.metainfo[i]["ID"] for i in X]     
        for record in reader
            gt = VCF.genotype(record, 1, "GT")
            return (contigs, length(split(gt, ['/', '|'])))
        end
    end
end

function get_ploidy_and_contigs(bcf::String, ::Val{:BCF})::Tuple{Vector{String}, Int}
    reader = BCF.Reader(open(bcf, "r")) do reader
        _header = header(reader)
        X = findall(i -> metainfotag(_header.metainfo[i]) == "contig", 1:length(_header))
        contigs = [_header.metainfo[i]["ID"] for i in X]     
        for record in reader
            gt = BCF.genotype(record, 1, "GT")
            return (contigs, length(split(gt, ['/', '|'])))
        end
    end
end

"""
    get_samples(vcf::String, :VCF) -> Vector{String}
    get_samples(bcf::String, :BCF) -> Vector{String}

Parse a BCF/VCf file and determine the samples in it from the header
"""
get_samples(vcf::String, fmt::Symbol) = get_samples(vcf::String, Val(fmt))

function get_samples(vcf::String, ::Val{:VCF})::Vector{String}
    reader = VCF.Reader(safe_read(vcf)) do reader
        return header(reader).sampleID
    end
end

function get_samples(bcf::String, ::Val{:BCF})::Vector{String}
    reader = BCF.Reader(open(bcf, "r")) do reader
        return header(reader).sampleID
    end
end

"""
    vartype(ref::String, alt::Vector{String}) -> Symbol

Assess what type of variant (`:snp` or `:indel`) a locus
is based on what the `ref` and `alt` alleles are. Returns
a `Symbol`.
"""
function vartype(ref::String, alt::Vector{String})::Symbol
    l_ref = length(ref)
    l_alts = length.(alt)
    if l_ref == 1 && all(==(1), l_alts)
        return :snp
    else
        return :indel
    end
end

"""
    get_sample_variants(vcf::String, :VCF, sample_number::Int)
    get_sample_variants(bcf::String, :BCF, sample_number::Int)

For a given `sample_number`, returns a Dict of the variants as a Vector of Pairs,
given as `position::Int => variant::String` e.g. `"chr1_1" => [192=>"T", 2427=>"A", 2582=>"C"]`
"""
get_sample_variants(vcf::String, fmt::Symbol, sample_number::Int) = get_sample_variants(vcf, Val(fmt), sample_number)

function get_sample_variants(vcf::String, ::Val{:VCF}, sample_number::Int)::Dict{String, Vector{Mutation}}
    if !isfile(vcf)
        error("$vcf does not exist.")
    end
    contigs,ploidy = get_ploidy_and_contigs(vcf, :VCF)
    out_dict = Dict{String, Vector{Mutation}}()
    for contig in contigs
        @simd for haplotype in 1:ploidy
            out_dict["$(contig)_$haplotype"] = Mutation[]
        end
    end
    reader = VCF.Reader(safe_read(vcf))
    @inbounds for record in reader
        alt = VCF.alt(record)
        ref = VCF.ref(record)
        _vartype = vartype(ref, alt)
        chrom = VCF.chrom(record)
        pos = VCF.pos(record)
        gt = VCF.genotype(record, sample_number, "GT")
        alleles = parse.(UInt8, split(gt, ['/', '|']))
        @inbounds @simd for i in findall(!iszero, alleles)
            @inbounds push!(out_dict["$(chrom)_$i"], Mutation(pos, _vartype, ref, alt[alleles[i]]))
        end
    end
    close(reader)
    return out_dict
end

function get_sample_variants(bcf::String, ::Val{:BCF}, sample_number::Int)::Dict{String, Vector{Mutation}}
    if !isfile(bcf)
        error("$bcf does not exist.")
    end
    contigs,ploidy = get_ploidy_and_contigs(bcf, :BCF)
    out_dict = Dict{String, Vector{Mutation}}()
    for contig in contigs
        @simd for haplotype in 1:ploidy
            out_dict["$(contig)_$haplotype"] = Mutation[]
        end
    end
    reader = BCF.Reader(open(bcf, "r"))
    @inbounds for record in reader
        alt = BCF.alt(record)
        ref = BCF.ref(record)
        _vartype = vartype(ref, alt)
        chrom = BCF.chrom(record)
        pos = BCF.pos(record)
        gt = BCF.genotype(record, sample_number, "GT")
        alleles = parse.(UInt8, split(gt, ['/', '|']))
        @inbounds @simd for i in findall(!iszero, alleles)
            @inbounds push!(out_dict["$(chrom)_$i"], Mutation(pos, _vartype, ref, alt[alleles[i]]))
        end
    end
    close(reader)
    return out_dict
end

"""
    mutate!(seq, mutation::Mutation)
    mutate!(seq::LongDNA{4}, ::Val{:snp|:indel}, position::Int, replacement::String)

Does an in-place mutation of `seq` given a `Mutation`, which contains the position, type, and variant nucleotides.
Dispatches on different mutation types: `:snp`, `:indel`
"""
function mutate!(seq::LongDNA{4}, mutation::Mutation)
    @inbounds mutate!(seq, Val(mutation.type), mutation.position, mutation.ref, mutation.alt)
end

function mutate!(seq::LongDNA{4}, ::Val{:snp}, position::Int, ref::String, replacement::String)
    @inbounds seq[position] = replacement[1]
    return seq
end

function mutate!(seq::LongDNA{4}, ::Val{:indel}, position::Int, ref::String, replacement::String)
    position_end = position + length(ref) - 1 
    spliceinto!(seq, position:position_end, replacement)
end

function build_sample_schema(schema::Dict{String,Schema}, variants::Dict{String,Vector{Mutation}},
                             coverage::Real, params::SimParams, sample::String)
    d = Dict{String,Schema}()
    bases_per_fragment = params.length_R1 + something(params.length_R2, 0)
    for (key, mutations) in variants
        chrom, haplotype_text = rsplit(key, '_'; limit=2)
        haplotype = parse(Int, haplotype_text)
        # The reference schema was built from one FASTA, indexed as haplotype 1.
        seq = copy(schema["$(chrom)_1"].sequence)
        for variant in filter(i -> i.type == :snp, mutations)
            mutate!(seq, variant)
        end
        # Apply indels from the end so they do not shift the remaining coordinates.
        for variant in reverse(filter(i -> i.type != :snp, mutations))
            mutate!(seq, variant)
        end
        n_bases_N = count(==(DNA_N), seq)
        label = "Contig '$chrom', haplotype $haplotype, sample '$sample'"
        validate_contig(seq, n_bases_N, params, label)
        fragments_required = required_fragments(coverage, length(seq) - n_bases_N, bases_per_fragment)
        d[key] = Schema(haplotype, String(chrom), fragments_required, seq)
    end
    return d
end
