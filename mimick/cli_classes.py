#! /usr/bin/env python3

import click as _click

class ReadLengths(_click.ParamType):
    """Accept one read length or two comma-separated mate lengths."""

    name = "readlengths"

    def convert(self, value, param, ctx):
        lengths = value.split(",")
        if len(lengths) not in (1, 2):
            self.fail("Provide R1 for single-end reads or R1,R2 for paired-end reads.", param, ctx)
        try:
            lengths = [int(length) for length in lengths]
        except ValueError:
            self.fail("Read lengths must be integers.", param, ctx)
        for mate, length in enumerate(lengths, start=1):
            if length < 10:
                self.fail(f"R{mate} reads must be at least 10 bp. (input: {length})", param, ctx)
        return lengths


class FragmentLength(_click.ParamType):
    """A class for a click type which accepts three integers, separated by a comma."""
    name = "readlengths"
    def convert(self, value, param, ctx):
        try:
            MIN,MEAN,MAX = value.split(",")
        except ValueError:
            self.fail(f"{value} is not in int,int,int format", param, ctx)
        try:
            MIN = int(MIN)
        except ValueError:
            self.fail(f"{MIN} is not an integer.", param, ctx)
        try:
            MEAN = int(MEAN)
        except ValueError:
            self.fail(f"{MEAN} is not an integer.", param, ctx)
        try:
            MAX = int(MAX)
        except ValueError:
            self.fail(f"{MAX} is not an integer.", param, ctx)
        if MIN <50:
            self.fail(f"Minimum fragment length must must be at least 50 bp. (input: {MIN})", param, ctx)
        if MAX < MIN:
            self.fail(f"Maximum fragment length must be equal or greater than minimum. (input: {MAX})", param, ctx)
        if MEAN not in range(MIN, MEAN+1):
            self.fail(f"Mean fragment length must be between minimum and maximum. (input: {MEAN})", param, ctx)
        return [MIN, MEAN, MAX]