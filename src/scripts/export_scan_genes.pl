#!/usr/bin/env perl
# Gene-model compatibility adapter only: no BAM reading or read counting here.
use strict;
use warnings;
use GeneModel;
my ($model_file, $dictionary) = @ARGV;
die "Usage: export_scan_genes.pl refFlat.txt chromosome_lengths.tsv\n" unless $dictionary;
my $model = GeneModel->new();
$model->from_file($model_file, 'REFFLAT');
open(my $dict, '<', $dictionary) or die "$dictionary: $!";
while (my $line = <$dict>) {
    chomp $line;
    my ($chrom, $length) = split(/\t/, $line);
    my $full = $chrom =~ /chr/ ? $chrom : "chr$chrom";
    for my $strand ('+', '-') {
        my $tree = $model->sub_model($full, $strand);
        next unless $tree;
        for my $node ($tree->intersect([1, $length])) {
            my $gene = $node->val;
            print join("\t", $gene->name, $chrom, $gene->start, $gene->end,
                       $strand, $gene->get_mRNA_length), "\n";
        }
    }
}
