#!/usr/bin/env perl
# Reference oracle for native codon maps and fragments, never a runtime adapter.
use strict;
use warnings;
use JSON::PP;
use RefFlat2Genome;
use MiscUtils qw(dump_die);
use Bio::Tools::CodonTable;
my ($fasta, $refflat, $proteins, $request, $source) = @ARGV;
my $data = decode_json(do {local $/; open my $fh, '<', $request or die $!; <$fh>});
my $r2g = RefFlat2Genome->new(-fasta => $fasta, -cache_genome_mappings => 1);
$r2g->parse(-refflat => $refflat, -refgene2protein => $proteins);
my $UTR_TUPLE_SEARCH_WIGGLE_CODONS = 3;
my $VERBOSE = 0;
my $text = do {local $/; open my $fh, '<', $source or die $!; <$fh>};
$text =~ /(^sub get_aa_fragment\s*\{.*?)(?=^sub )/msg or die 'No fragment function';
eval $1;
die $@ if $@;
my %out;
foreach my $accession (@{$data->{accessions}}) {
    my $set = $r2g->find(-accession => $accession);
    my @hits;
    foreach my $hit (@$set) {
        my @map;
        my @fragments;
        if ($hit->{codon_map}) {
            foreach my $e (@{$hit->{codon_map}}) {
                my %copy;
                foreach my $key (qw(ref_base_num exon_number in_cds in_utr codon_number codon_base coding_base_number AA ref_base_genome ref_base_transcript)) {
                    $copy{$key} = $e->{$key};
                }
                push @map, \%copy;
            }
            foreach my $index (0, 1, 3, 9, 30, 70, $#map) {
                next if $index > $#map;
                foreach my $direction (-1, 1) {
                    my @value = get_aa_fragment(-hit => $hit, -index => $index, -length => 10, -direction => $direction);
                    push @fragments, [$index, $direction, \@value];
                }
            }
        }
        push @hits, {status => $hit->{aa_trans_status}, map => \@map, fragments => \@fragments};
    }
    $out{$accession} = \@hits;
}
my $ct = Bio::Tools::CodonTable->new();
my %codons;
foreach my $codon (@{$data->{codons}}) { $codons{$codon} = $ct->translate($codon); }
print encode_json({transcripts => \%out, codons => \%codons});
