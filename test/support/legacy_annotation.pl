#!/usr/bin/env perl
# Reference oracle only. Production Python/Rust annotation does not invoke Perl.
use strict;
use warnings;
use JSON::PP;
use GeneModel;
use CiceroUtil qw(rev_comp);
my ($source, $model, $input) = @ARGV;
my $gm = GeneModel->new();
$gm->from_file($model, 'REFFLAT');
my $data = decode_json(do {local $/; open my $fh, '<', $input or die $!; <$fh>});
my @complex_regions = @{$data->{complex_regions} || []};
my %enhancer_activated_genes = %{$data->{enhancers} || {}};
my $debug = 0;
my $text = do {local $/; open my $fh, '<', $source or die $!; <$fh>};
my @names = qw(in_complex_region annotate sign annotate_enhancer_gene_bp annotate_bp get_type same_gene);
my $program = '';
foreach my $name (@names) {
    $text =~ /(^sub \Q$name\E\s*\{.*?)(?=^sub |^=head1|\z)/msg or die "Missing function $name";
    $program .= $1 . "\n";
}
eval $program;
die $@ if $@;
my @output;
foreach my $sv (@{$data->{variants}}) {
    push @output, annotate($gm, $sv);
}
print encode_json(\@output);
