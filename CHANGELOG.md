## Features
- single-end reads are now supported
- early detection of impossible parameter combinations
  - detection considers input data too

## Fixes
- `N` nucleotides are now correctly scanned
- better schema tracking to reduce going over-target
- genomic coverage target more accurate in output
- molecules-per is properly respected

## Breaking Changes
- the `mimick` command is now a Julia program; Julia 1.12 or newer is required
- `install_mimick` and `test_mimick` are removed
- `--read-lengths` with a single length now produces single-end reads
- `--insert-stdev` and `--insert-size` are replaced with `--insert-length`
  - `--insert-length min,mean,max` now handles it all (see below)
- the `standard` prefix for `--format` options has been shortened to `std` (e.g., `std:haplotagging`)

## New simulation strategy (breaking)
There was a considerable revision of how molecule and insert sampling happens. 
- molecule sizes are now drawn from a gamma distribution (previously exponential)
- insert (fragment) counts per molecule are drawn from a poisson distribution (previously exponential)
  - this new model better respects singleton ratios, creating a hard minimum of 2 fragments per molecules
  when singletons=0 and _additional_ inserts are drawn from a poisson distribution
- insert sizes are now bound by the `min` and `max` of `--insert-length` to reflect library size selection


