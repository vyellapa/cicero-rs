#!/usr/bin/env perl
# Policy reference only, exercising real BioPerl PSL parsing and CiceroExtTools.
use strict;
use warnings;
use JSON::PP;
use CiceroExtTools;
use Bio::SearchIO;
my ($fasta, $psl, $chromosome, $site, $clip, $length) = @ARGV;
my $parser = Bio::SearchIO->new(-file => $psl, -format => 'psl');
my @results;
my @coordinates;
while (my $result = $parser->next_result) {
    push @results, $result;
    my @hits;
    while (my $hit = $result->next_hit) {
        my @hsps;
        while (my $h = $hit->next_hsp) {
            my ($matches) = $h->matches;
            push @hsps, {hit_query_length => $hit->query_length, qstart => $h->start('query'), qend => $h->end('query'),
               tstart => $h->start('hit'), tend => $h->end('hit'), strand => $h->strand('query'),
               qblocks => $h->gap_blocks('query'), tblocks => $h->gap_blocks('hit'),
               matches => $matches, mismatches => $h->mismatches};
        }
        push @hits, [$hit->name, \@hsps];
    }
    push @coordinates, [$result->query_name, \@hits];
}
my $m = Mapper->new(-MIN_HIT_LEN => 25, -MAX_NUM_HITS => 3, -MIN_FS_DIST => 100000);
my @args = (-QUERY => $fasta, -scChr => $chromosome, -scSite => $site, -CLIP => $clip, -READ_LEN => $length, -RESULT => \@results);
my ($bad, $sc, $best) = $m->remove_artificial_contigs(@args);
my @from_sc = $m->sv_from_SC_mapping(@args, -SC => $sc);
my $partial = $m->select_sc_contig(@args, -BAD => $bad);
my (%intra, %other);
# Clone between calls: the legacy repeat scorer mutates shared breakpoint hashes.
foreach my $name (sort keys %{$partial}) {
    my $pm = decode_json(encode_json($partial->{$name}));
    my @rows = $m->overhang_intrachr_mapping(@args, -SC_PM => $pm);
    $intra{$name} = \@rows;
    $pm = decode_json(encode_json($partial->{$name}));
    my @other_rows = $m->select_overhang_mapping($psl, '0:0', $pm, @results);
    $other{$name} = \@other_rows;
}
print encode_json({coordinates => \@coordinates, bad => [sort keys %$bad], sc => [sort keys %$sc],
    best => $best, from_sc => \@from_sc, partial => $partial, intra => \%intra, other => \%other});
