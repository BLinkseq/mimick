MIMICKCLIVCF = '''\
using MimickLinkedReads; mimick({fa}, "{vcf}", "{fmt}", outdir = "{output_prefix}", coverage = {genomic_coverage}, coverage_mode = :{coverage_mode}, \
n_molecules = {molecules_per}, mol_coverage = {molecule_coverage}, mol_length = {molecule_length}, insert_length = {insert_length}, \
read_length = Int{read_lengths}, singletons = {singletons}, circular = {circular}, attempts = {molecule_attempts}, \
seed = {seed}, mask = {mask_n}, quiet = {quiet})
'''

MIMICKCLI = '''\
using MimickLinkedReads; mimick({fa}, "{fmt}", prefix = "{output_prefix}", coverage = {genomic_coverage}, coverage_mode = :{coverage_mode}, \
n_molecules = {molecules_per}, mol_coverage = {molecule_coverage}, mol_length = {molecule_length}, \
insert_length = {insert_length}, read_length = Int{read_lengths}, \
singletons = {singletons}, circular = {circular}, attempts = {molecule_attempts}, seed = {seed}, mask = {mask_n}, \
quiet = {quiet})
'''