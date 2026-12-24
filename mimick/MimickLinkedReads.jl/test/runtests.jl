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
