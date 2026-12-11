#!/usr/bin/env python3

from mimick import MIMICKCLIVCF, MIMICKCLI
import os
import subprocess
import sys
import rich_click as click
from rich import print as rprint
from .cli_classes import ReadLengths, FragmentLength

config = click.RichHelpConfiguration(
    max_width=80,
    theme = "magenta2-slim",
    use_markdown=True,
    show_arguments=False,
    style_options_panel_border = "magenta",
    style_commands_panel_border = "yellow",
    style_option_default= "dim",
    style_deprecated="dim red",
    options_table_column_types = ["opt_long", "opt_short", "help"],
    options_table_help_sections = ["required", "help", "default"]
)

@click.version_option("0.0.0", prog_name="mimick")
@click.command(epilog = "Documentation: https://blinkseq.github.io/mimick/", no_args_is_help = True)
@click.rich_config(config)
@click.option_panel(
    "General Options",
    options = ["--circular", "--output-prefix", "--quiet", "threads", "--seed", "--vcf", "--version", "--help"],
    title_style="yellow"
)
@click.option_panel(
    "Linked-Read Simulation",
    options = ["--coverage-mode", "--format", "--genomic-coverage", "--insert-range", "--insert-size", "--mask-n", "--molecule-attempts", "--molecule-coverage", "--molecule-length", "--molecules-per", "--read-lengths", "--singletons"],
    title_style="yellow"
)
@click.option('-c', '--circular', is_flag= True, default = False, help = 'contigs are circular/prokaryotic')
@click.option('-o', '--output-prefix', help='output file prefix', type = click.Path(exists = False, writable=True, resolve_path=True), default = "simulated/SIM", show_default=True)
@click.option('-q', '--quiet', is_flag= True, default = False, help = 'toggle to hide progress bar')
@click.option('-m', '--mask-n', is_flag= True, default = False, help = 'Replace Ns in the fasta file(s) with random ATCG bases')
@click.option('-t', '--threads', help='number of threads to use for multi-sample simulation', type=click.IntRange(min=2), default=2, show_default=True)
@click.option('-s', '--seed', help='random seed for simulation', type=click.IntRange(min=-1, clamp = True), default=-1)
@click.option('-f', '--format', 'fmt', help='FASTQ output format',show_default=True, default = "std:haplotagging", type = click.Choice(["10x", "stlfr", "standard", "std:haplotagging", "std:stlfr", "haplotagging", "tellseq"], case_sensitive=False))
@click.option('-g', '--genomic-coverage', help='mean coverage (depth) target for simulated data', show_default=True, default=30.0, type=click.FloatRange(min=0.05))
@click.option('-e', '--coverage-mode', type=click.Choice(['bases', 'inserts'], case_sensitive=False), default='bases', show_default=True, help='Count sequenced bases or full insert spans toward genomic coverage.')
@click.option('-i', '--insert-length', help='min,mean,max outer distance between the two read ends in bp (total fragment length)', default="300,350,800", show_default=True, type=FragmentLength())
@click.option('-A', '--molecule-attempts', help='how many tries to create a molecule with <5% ambiguous bases', show_default=True, default=300, type=click.IntRange(min=5))
@click.option('-C', '--molecule-coverage', help='mean fraction of the molecule spanned by inserts if <1, else mean insert count (for non-singleton molecules)', default=0.2, show_default=True, type=click.FloatRange(min=0.00001))
@click.option('-L', '--molecule-length', help='mean length of molecules in bp', show_default=True, default=80000, type=click.IntRange(min=300))
@click.option('-N', '--molecules-per', help='mean number of unrelated molecules per barcode per chromosome, where a negative number (e.g. `-2`) will use a fixed number of unrelated molecules and a positive one will draw from a distribution', default=2, show_default=True, type=int)
@click.option('-l', '--read-lengths', help='read lengths in bp. Use R1 for single-end or R1,R2 for paired-end.', default="150,150", show_default=True, type=ReadLengths())
@click.option('-S', '--singletons', help='proportion of molecules that will only have one sequenced insert', default=0, show_default=True, type=click.FloatRange(0,1))
@click.option('-v', '--vcf', help='VCF-formatted file containing genotypes from which to create per-sample haplotypes', type = click.Path(exists=True, dir_okay=False, resolve_path=True, readable=True))
@click.argument('fasta', type = click.Path(exists=True, dir_okay=False, resolve_path=True, readable=True), nargs = -1, required=True)
def mimick(fasta, circular, quiet, mask_n, output_prefix, fmt, seed, threads, genomic_coverage, coverage_mode, insert_length,read_lengths,molecule_coverage, molecule_attempts, molecule_length, molecules_per, singletons, vcf):
    """
    Simulate linked-read FASTQ data for one or many individuals

    There are two modes of operation:
    1. Input one or more **FASTA** files (haplotypes) to simulate linked reads for a single individual.
    2. Input one **FASTA** and **VCF** file to simulate linked reads for all samples in the VCF file with haplotypes reflective of their SNPs and indels.

    Output `--format` options:
    - `10x`, `haplotagging`, `stlfr`, `tellseq`: platform-native formats
    - `standard`: standard format with TELL-seq nucleotide barcodes
    - `std:stlfr`: standard format with stLFR barcodes
    - `std:haplotagging`: standard format with haplotagging barcodes

    Standard format stores barcodes in a `BX:Z` tag, with validity in a `VX:i` tag.
    All output is demultiplexed except `10x`. Below are the common linked-read chemistries
    and their configurations:

    | chemistry    | `--format`       |`--read-lengths` |
    | :----------- | :----------------|:--------------: |
    | 10x          | 10x              |    134,150      |
    | blinkseq     | std:haplotagging |    125,150      |
    | haplotagging | haplotagging     |    150,150      |
    | stlfr        | stlfr            |    150,108      |
    | tellseq      | tellseq          |    132,150      |
    """
    if sum(read_lengths) > molecule_length:
        rprint(f"[red]ERROR[/]: The sum of the read lengths {read_lengths} cannot exceed the average molecule length ({molecule_length}).", file = sys.stderr)
        sys.exit(1)

    fmt: str = ("tenx" if fmt == "10x" else fmt).replace('std', 'standard')
    cmd = ["julia", "--threads", f"{threads}", "-e"]
    circular = f"{circular}".lower()
    quiet = f"{quiet}".lower()
    mask_n = f"{mask_n}".lower()
    if vcf:
        fa = f'"{fasta[0]}"'
        cmd.append(
            MIMICKCLIVCF.format(
                fa = fa,
                vcf = vcf,
                fmt = fmt,
                output_prefix = output_prefix,
                genomic_coverage = genomic_coverage,
                coverage_mode = coverage_mode,
                molecules_per = molecules_per,
                molecule_coverage = molecule_coverage,
                molecule_length = molecule_length,
                insert_length = insert_length,
                read_lengths = read_lengths,
                singletons = singletons,
                circular = circular,
                molecule_attempts = molecule_attempts,
                seed = seed,
                mask_n = mask_n,
                quiet = quiet
            )
        )
    else:
        fa = "[" + ", ".join(f'"{i}"' for i in fasta) + "]"
        cmd.append(
            MIMICKCLI.format(
                fa = fa,
                fmt = fmt,
                output_prefix = output_prefix,
                genomic_coverage = genomic_coverage,
                coverage_mode = coverage_mode,
                molecules_per = molecules_per,
                molecule_coverage = molecule_coverage,
                molecule_length = molecule_length,
                insert_length = insert_length,
                read_lengths = read_lengths,
                singletons = singletons,
                circular = circular,
                molecule_attempts = molecule_attempts,
                seed = seed,
                mask_n = mask_n,
                quiet = quiet
            )
        )
    if "MimickLinkedReads" not in pkglist():
        mimick_install()
    with subprocess.Popen(cmd) as mmk:
        exitcode = 0
        try:
            exitcode = mmk.wait()
            if exitcode != 0:
                raise Exception
        except KeyboardInterrupt:
            rprint("[yellow]Terminating Mimick")
        except Exception as e:
            rprint(f"[red]{e}")
        finally:
            if exitcode != 0:
                sys.exit(1)

def pkglist():
    x = subprocess.run(
        ["julia", "-e", 'using Pkg; foreach(p -> println(p.name), values(Pkg.dependencies()))'],
        capture_output=True, text=True
    )
    return x.stdout.split()

def mimick_install(threads:int=2):
    """Install the Mimick Julia backend"""
    import mimick
    rprint("[magenta]Installing the MimickLinkedreads Julia backend.\nThis typically only needs to happen once.")
    try:
        mmpath = os.path.join(os.path.dirname(mimick.__path__[0]), "mimick", "MimickLinkedReads.jl/")
        subprocess.run([
            "julia",
            "--threads", f"{threads}",
            "-e",
            f'using Pkg; Pkg.develop(path="{mmpath}/"); using MimickLinkedReads'
        ])
    except Exception as e:
        print("Failed to install MimickLinkedReads.jl. See the Julia error:")
        print(e)

def mimick_test():
    """
    A simple function to make sure MimickLinkedReads is correctly installed and visible
    """
    try:
        rprint("Is MimickLinkedReads.jl installed?", end = " ")
        if "MimickLinkedReads" not in pkglist():
            rprint("[yellow]❌\nInstalling MimickLinkedReads.jl")
            mimick_install()
        else:
            rprint("[green]✓")
        rprint("Does MimickLinkedReads.jl import?", end = " ")
        cmd = subprocess.run(["julia", "-e", "using MimickLinkedReads"], text = True, capture_output=True)
        if cmd.returncode != 0:
            rprint("[yellow]❌")
            rprint("[red]" + cmd.stderr, end = "")
            raise Exception
        rprint("[green]✓")
        print("Success!")
    except Exception as e:
        print("Failure!")
        sys.exit(1)
