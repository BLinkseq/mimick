using MimickLinkedReads
using Test

const CLI = MimickLinkedReads.CLI

quiet_run(args) = redirect_stdio(() -> CLI.run_cli(args); stdout = devnull, stderr = devnull)

@testset "command line" begin
    @test CLI.reorder(CLI.parser(), ["-cqg10", "a.fa", "-N", "-2", "--seed=3", "b.fa", "--", "-c.fa"]) ==
          (["-cqg10", "-N", "-2", "--seed=3"], ["a.fa", "b.fa", "-c.fa"])
    @test quiet_run(String[]) == 2
    @test quiet_run(["--help"]) == 0
    @test quiet_run(["--version"]) == 0

    mktempdir() do dir
        fasta = joinpath(dir, "in.fa")
        write(fasta, ">c1\n" * repeat("ACGTTGCAGGATCCATGACT", 500) * "\n")
        for bad in (["-h"], ["-t1"], ["-g0"], ["-g", "x"], ["-e", "reads"], ["-i", "300,350"], ["-i", "40,350,800"], ["-i", "300,900,800"], ["-A4"], ["-C0"],
                    ["-L299"], ["-S2"], ["-l", "150,150,150"], ["-l", "150,9"], ["-f", "bam"], ["--circular=1"],
                    ["-v", dir], ["--nope"], ["--circ"], ["-z"])
            @test quiet_run([bad; fasta]) == 2
        end
        @test quiet_run(["-q"]) == 2
        @test quiet_run([joinpath(dir, "missing.fa")]) == 2
        @test quiet_run(["-L300", "-l", "200,200", fasta]) == 1

        # `-t` matches this process, so nothing is respawned
        if Threads.nthreads() >= 2
            out = joinpath(dir, "out") * "/"
            @test quiet_run(["-q", "-t$(Threads.nthreads())", "-g1", "-L1000", "-o", out, fasta]) == 0
            @test isfile(joinpath(dir, "out.R1.fq.gz"))  # trailing slash is dropped, as before
            @test quiet_run(["-q", "-t$(Threads.nthreads())", "-g1", "-L1000", "-l150", "-e", "INSERTS", "-o", out * "se", fasta]) == 0
            @test isfile(joinpath(dir, "out", "se.R1.fq.gz")) && !isfile(joinpath(dir, "out", "se.R2.fq.gz"))
        end
    end
end

@testset "molecule coverage warning" begin
    M = MimickLinkedReads
    params = M.SimParams("x", 350, [300, 800], 150, 150, 2, 80000, 0.2, 0.0)
    schema = Dict{String,M.Schema}()
    for haplotype in 1:2, (name, n) in (("short", 1004), ("long", 200_000))
        schema["$(name)_$haplotype"] = M.Schema(haplotype, name, 1, M.LongDNA{4}("A"^n))
    end
    warning = mktemp() do path, io
        redirect_stderr(() -> M.warn_molecule_coverage(schema, params), io)
        flush(io)
        read(path, String)
    end
    @test occursin("1 contig(s)", warning)
    @test count("short (1004 bp): 69.72%", warning) == 1
    @test !occursin("long (", warning)
end

@testset "one coverage warning for all VCF samples" begin
    mktempdir() do dir
        fasta = joinpath(dir, "in.fa")
        vcf = joinpath(dir, "in.vcf")
        write(fasta, ">short\n" * repeat("ACGTTGCAGGATCCATGACT", 50) * "\n")
        write(vcf, """
        ##fileformat=VCFv4.2
        ##contig=<ID=short,length=1000>
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3
        short\t1\t.\tA\tG\t.\t.\t.\tGT\t1|0\t0|1\t1|1
        """)
        log = joinpath(dir, "stderr")
        open(log, "w") do io
            redirect_stderr(io) do
                MimickLinkedReads.mimick(fasta, vcf, "standard"; outdir = joinpath(dir, "out"), coverage = 1.0,
                    insert_length = [300, 350, 800], singletons = 0.0, seed = 1, quiet = true)
            end
        end
        warning = read(log, String)
        @test count("Warning:", warning) == 1
        @test count("short (1000 bp)", warning) == 1
    end
end
