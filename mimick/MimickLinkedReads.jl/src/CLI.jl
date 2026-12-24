module CLI

using ArgParse
import ..MimickLinkedReads: mimick as simulate

struct CLIError <: Exception
    code::Int
    message::String
end
usage_error(message) = throw(CLIError(2, message))

const FORMATS = ("10x", "stlfr", "standard", "std:haplotagging", "std:stlfr", "haplotagging", "tellseq")
const COVERAGE_MODES = ("bases", "inserts")

const DESCRIPTION = """
Simulate linked-read FASTQ data for one or many individuals

There are two modes of operation:
1. Input one or more FASTA files (haplotypes) to simulate linked reads for a
   single individual.
2. Input one FASTA and VCF file to simulate linked reads for all samples in the
   VCF file with haplotypes reflective of their SNPs and indels.

Output --format options:
- 10x, haplotagging, stlfr, tellseq: platform-native formats
- standard: standard format with TELL-seq nucleotide barcodes
- std:stlfr: standard format with stLFR barcodes
- std:haplotagging: standard format with haplotagging barcodes

Standard format stores barcodes in a BX:Z tag, with validity in a VX:i tag.
All output is demultiplexed except 10x. Common linked-read chemistries:

  chemistry       --format            --read-lengths
  10x             10x                 134,150
  blinkseq        std:haplotagging    125,150
  haplotagging    haplotagging        150,150
  stlfr           stlfr               150,108
  tellseq         tellseq             132,150
"""

function parser()
    settings = ArgParseSettings(prog = "mimick", description = DESCRIPTION,
        epilog = "Documentation: https://blinkseq.github.io/mimick/",
        preformatted_description = true, add_help = false,
        exc_handler = (_, error) -> throw(error))

    add_arg_group!(settings, "General Options")
    @add_arg_table! settings begin
        "--circular", "-c"
            help = "contigs are circular/prokaryotic"
            action = :store_true
        "--output-prefix", "-o"
            help = "output file prefix"
            metavar = "PATH"
            default = "simulated/SIM"
        "--quiet", "-q"
            help = "toggle to hide progress bar"
            action = :store_true
        "--threads", "-t"
            help = "number of threads to use for multi-sample simulation, at least 2"
            arg_type = Int
            default = 2
            range_tester = x -> x >= 2
        "--seed", "-s"
            help = "random seed for simulation, values below -1 are treated as -1"
            arg_type = Int
            default = -1
        "--vcf", "-v"
            help = "VCF-formatted file containing genotypes from which to create per-sample haplotypes"
            metavar = "FILE"
        "--version"
            help = "show the version and exit"
            action = :store_true
        "--help"
            help = "show this message and exit"
            action = :store_true
    end

    add_arg_group!(settings, "Linked-Read Simulation")
    @add_arg_table! settings begin
        "--format", "-f"
            help = "FASTQ output format: " * join(FORMATS, ", ")
            default = "std:haplotagging"
            range_tester = x -> lowercase(x) in FORMATS
        "--genomic-coverage", "-g"
            help = "mean coverage (depth) target for simulated data, at least 0.05"
            arg_type = Float64
            default = 30.0
            range_tester = x -> x >= 0.05
        "--coverage-mode", "-e"
            help = "count sequenced bases or full insert spans toward genomic coverage: " * join(COVERAGE_MODES, ", ")
            default = "bases"
            range_tester = x -> lowercase(x) in COVERAGE_MODES
        "--insert-length", "-i"
            help = "min,mean,max outer distance between the two read ends in bp (total fragment length)"
            metavar = "MIN,MEAN,MAX"
            default = "300,350,800"
        "--mask-n", "-m"
            help = "replace Ns in the fasta file(s) with random ATCG bases"
            action = :store_true
        "--molecule-attempts", "-A"
            help = "how many tries to create a molecule with <5% ambiguous bases, at least 5"
            arg_type = Int
            default = 300
            range_tester = x -> x >= 5
        "--molecule-coverage", "-C"
            help = "mean fraction of the molecule spanned by inserts if <1, else mean insert count " *
                   "(for non-singleton molecules)"
            arg_type = Float64
            default = 0.2
            range_tester = x -> x >= 0.00001
        "--molecule-length", "-L"
            help = "mean length of molecules in bp, at least 300"
            arg_type = Int
            default = 80000
            range_tester = x -> x >= 300
        "--molecules-per", "-N"
            help = "mean number of unrelated molecules per barcode per chromosome, where a negative " *
                   "number (e.g. -2) will use a fixed number of unrelated molecules and a positive one " *
                   "will draw from a distribution"
            arg_type = Int
            default = 2
        "--read-lengths", "-l"
            help = "read lengths in bp. Use R1 for single-end or R1,R2 for paired-end"
            metavar = "R1[,R2]"
            default = "150,150"
        "--singletons", "-S"
            help = "proportion of molecules that will only have one sequenced insert, between 0 and 1"
            arg_type = Float64
            default = 0.0
            range_tester = x -> 0 <= x <= 1
        "fasta"
            help = "input FASTA file(s)"
            metavar = "FASTA"
            nargs = '*'
    end
    return settings
end

# ArgParse needs the input files to be adjacent and accepts abbreviated long names. The former
# CLI did neither, so move the options in front of the files and require exact names.
function reorder(settings, argv)
    fields = settings.args_table.fields
    takes_value = Dict{String,Bool}()
    for field in fields, name in [("--" .* field.long_opt_name); ("-" .* field.short_opt_name)]
        takes_value[name] = field.action == :store_arg
    end
    options, files = String[], String[]
    queue = collect(String, argv)
    while !isempty(queue)
        arg = popfirst!(queue)
        if arg == "--"
            append!(files, queue)
            break
        elseif !startswith(arg, "-") || arg == "-"
            push!(files, arg)
            continue
        end
        push!(options, arg)
        if startswith(arg, "--")
            name = first(split(arg, '='))
            haskey(takes_value, name) || usage_error("No such option: $name")
            needs_next = takes_value[name] && !occursin('=', arg)
        else
            # in a group such as `-cqg10`, the first option that takes a value uses up the rest
            chars = collect(arg)[2:end]
            i = findfirst(c -> get(takes_value, "-$c", true), chars)
            i === nothing || haskey(takes_value, "-$(chars[i])") || usage_error("No such option: -$(chars[i])")
            needs_next = i == length(chars)
        end
        needs_next && !isempty(queue) && push!(options, popfirst!(queue))
    end
    return options, files
end

invalid(name, why) = usage_error("Invalid value for '--$name': $why")

# Like Python's os.path.realpath: absolute, symlinks resolved, no trailing slash, need not exist.
function resolve(path)
    ispath(path) && return realpath(path)
    parent, base = splitdir(rstrip(path, '/'))
    full = normpath(joinpath(resolve(isempty(parent) ? "." : parent), base))
    return length(full) > 1 ? String(rstrip(full, '/')) : full
end

function input_file(hint, path)
    why = !ispath(path) ? "does not exist" :
          isdir(path) ? "is a directory" :
          !Sys.isreadable(path) ? "is not readable" : nothing
    why === nothing || usage_error("Invalid value for $hint: File '$path' $why.")
    return resolve(path)
end

function integers(name, parts)
    return map(parts) do part
        n = tryparse(Int, part)
        n === nothing && invalid(name, "$part is not an integer.")
        n
    end
end

function parse_read_lengths(text)
    parts = split(text, ',')
    length(parts) in (1, 2) ||
        invalid("read-lengths", "Provide R1 for single-end reads or R1,R2 for paired-end reads.")
    lengths = integers("read-lengths", parts)
    for (mate, n) in enumerate(lengths)
        n < 10 && invalid("read-lengths", "R$mate reads must be at least 10 bp. (input: $n)")
    end
    return lengths
end

function parse_insert_length(text)
    parts = split(text, ',')
    length(parts) == 3 || invalid("insert-length", "$text is not in int,int,int format")
    lengths = integers("insert-length", parts)
    low, average, high = lengths
    low < 50 && invalid("insert-length", "Minimum fragment length must be at least 50 bp. (input: $low)")
    high < low && invalid("insert-length", "Maximum fragment length must be equal or greater than minimum. (input: $high)")
    low < average < high ||
        invalid("insert-length", "Mean fragment length must be strictly between minimum and maximum. (input: $average)")
    return lengths
end

# read once, at precompile time
const VERSION_STRING = string(pkgversion(@__MODULE__))

# Rendered into a buffer, so the precompiled code is the same for a terminal, pipe or file.
function print_help(settings)
    buffer = IOBuffer()
    ArgParse.show_help(buffer, settings; exit_when_done = false)
    print(String(take!(buffer)))
end

# Julia fixes its thread count at startup, so a different `--threads` needs a new process.
function rerun_with_threads(threads, argv)
    path = join(Base.load_path(), Sys.iswindows() ? ';' : ':')
    cmd = `$(Base.julia_cmd()) --threads=$threads --startup-file=no -m MimickLinkedReads $argv`
    process = run(ignorestatus(addenv(cmd, "JULIA_LOAD_PATH" => path)))
    throw(CLIError(process.termsignal == 0 ? process.exitcode : 128 + process.termsignal, ""))
end

function launch(args, argv)
    nthreads = args["threads"]
    fmt = lowercase(args["format"])
    fmt = fmt == "10x" ? "tenx" : replace(fmt, "std:" => "standard:")
    lengths = parse_read_lengths(args["read-lengths"])
    mol_length = args["molecule-length"]
    settings = (
        coverage = args["genomic-coverage"],
        n_molecules = args["molecules-per"],
        mol_coverage = args["molecule-coverage"],
        mol_length = mol_length,
        coverage_mode = Symbol(lowercase(args["coverage-mode"])),
        insert_length = parse_insert_length(args["insert-length"]),
        read_length = lengths,
        singletons = args["singletons"],
        circular = args["circular"],
        attempts = args["molecule-attempts"],
        seed = max(args["seed"], -1),
        mask = args["mask-n"],
        quiet = args["quiet"],
    )
    fasta = args["fasta"]
    vcf = args["vcf"]
    output_prefix = args["output-prefix"]
    isempty(fasta) && usage_error("Missing argument 'FASTA...'.")
    files = String[input_file("'FASTA...'", f) for f in fasta]
    vcf_file = vcf === nothing ? nothing : input_file("'--vcf'", vcf)
    ispath(output_prefix) && !Sys.iswritable(output_prefix) &&
        invalid("output-prefix", "Path '$output_prefix' is not writable.")
    prefix = resolve(output_prefix)
    sum(lengths) > mol_length && throw(CLIError(1, "ERROR: The sum of the read lengths $lengths cannot exceed the average molecule length ($mol_length)."))

    # never spawn a process while precompiling
    if Threads.nthreads() != nthreads && ccall(:jl_generating_output, Cint, ()) == 0
        rerun_with_threads(nthreads, argv)
    end

    if vcf_file === nothing
        simulate(files, fmt; prefix = prefix, settings...)
    else
        simulate(files[1], vcf_file, fmt; outdir = prefix, settings...)
    end
    return 0
end

"""
    run_cli(argv) -> Int

Run the command line `mimick argv...` and return its exit code.
"""
function run_cli(argv)::Int
    try
        settings = parser()
        if isempty(argv)
            print_help(settings)
            return 2
        end
        options, files = reorder(settings, argv)
        for option in options
            if option == "--help"
                print_help(settings)
                return 0
            elseif option == "--version"
                println("mimick, version ", VERSION_STRING)
                return 0
            end
        end
        args = try
            parse_args([options; "--"; files], settings)
        catch e
            e isa ArgParseError ? usage_error(e.text) : rethrow()
        end
        return launch(args, argv)
    catch e
        e isa CLIError || rethrow()
        if e.code == 2 && !isempty(e.message)
            print(stderr, "Usage: mimick [OPTIONS] FASTA...\nTry 'mimick --help' for help.\n\nError: ")
        end
        isempty(e.message) || println(stderr, e.message)
        return e.code
    end
end

end # module
