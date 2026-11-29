# Discovery contig-order regression

Small CAP3/PSL example from the local SJNBL034404_D1 compatibility run,
chr12:76056130. The same 20 input reads and identical CAP3 contigs exposed an
order-sensitive legacy Mapper choice between Contig2 and Contig4. Preserved
Perl outputs select the latter for NAP1L1/CDON. Tests replay the stored gfClient
outputs without running BAM extraction, CAP3 or a genome server.

The native order follows the seed-zero Perl 5.10 hash, including the hash copy
made by Mapper::run. The protocol was checked against the frozen interpreter;
reference implementation: https://github.com/Perl/perl5/blob/v5.10.1/hv.c
