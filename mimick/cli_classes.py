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


class ReadRange(_click.ParamType):
    """A class for a click type which accepts two integers, separated by a comma."""
    name = "readlengths"
    def convert(self, value, param, ctx):
        try:
            MIN,MAX = value.split(",")
        except ValueError:
            self.fail(f"{value} is not in int,int format", param, ctx)
        try:
            MIN = int(MIN)
        except ValueError:
            self.fail(f"{MIN} is not an integer.", param, ctx)
        try:
            MAX = int(MAX)
        except ValueError:
            self.fail(f"{MAX} is not an integer.", param, ctx)
        if MIN <10:
            self.fail(f"Minimum must must be at least 10 bp. (input: {MIN})", param, ctx)
        if MAX < MIN:
            self.fail(f"Maximum insert length must be equal or greater than minimum. (input: {MAX})", param, ctx)
        return [MIN, MAX]