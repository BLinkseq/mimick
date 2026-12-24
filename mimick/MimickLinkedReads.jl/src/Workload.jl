# Runs both modes of the command line on tiny inputs at precompile time, so the compiled code is cached.
@setup_workload begin
    seq = repeat("ACGTTGCAGGATCCATGACT", 500)
    vcf_text = """
    ##fileformat=VCFv4.2
    ##contig=<ID=c1,length=10000>
    ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1
    c1\t1\t.\tA\tG\t.\t.\t.\tGT\t1|0
    c1\t5\t.\tT\tTAA\t.\t.\t.\tGT\t0|1
    """
    @compile_workload begin
        mktempdir() do dir
            fasta = joinpath(dir, "in.fa.gz")
            vcf = joinpath(dir, "in.vcf.gz")
            for (path, text) in (fasta => ">c1\n$seq\n", vcf => vcf_text)
                stream = GzipCompressorStream(open(path, "w"))
                write(stream, text)
                close(stream)
            end
            single = joinpath(dir, "single")
            redirect_stdio(stdout = devnull, stderr = devnull) do
                for format in ("haplotagging", "stlfr", "tellseq", "10x", "standard", "std:stlfr", "std:haplotagging")
                    CLI.run_cli(["-q", "-m", "-g1", "-L1000", "-s1", "-f", format, "-o", single, fasta])
                end
                CLI.run_cli(["-q", "-g1", "-L1000", "-s1", "-e", "inserts", "-l", "150", "-o", single, fasta])
                CLI.run_cli(["-q", "-g1", "-L1000", "-s1", "-f", "standard", "-o", joinpath(dir, "multi"), "-v", vcf, fasta])
                for args in (["--help"], ["--version"], ["--nope"], ["-g0", fasta], String[])
                    CLI.run_cli(args)
                end
            end
        end
    end
end
