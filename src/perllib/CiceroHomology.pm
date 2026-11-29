package CiceroHomology;
use strict;
use warnings;

# Annotation only. This module has no access to fusion scores or filters.
sub new {
    my ($class, %args) = @_;
    my $self = bless { labels => {}, counts => {}, map => {}, %args }, $class;
    if ($self->{gene_map}) {
        $self->_read($self->{gene_map}, sub {
            my ($f, $where) = @_;
            die "$where: expected gene_id and gene_symbol\n" unless @$f == 2;
            return if $f->[0] eq 'gene_id' && $f->[1] eq 'gene_symbol';
            die "$where: conflicting gene ID mapping\n"
                if exists $self->{map}{$f->[0]} && $self->{map}{$f->[0]} ne $f->[1];
            $self->{map}{$f->[0]} = $f->[1];
        });
    }
    if ($self->{pairs}) {
        $self->_read($self->{pairs}, sub {
            my ($f, $where) = @_;
            die "$where: expected geneA, geneB, relationship\n" unless @$f == 3;
            return if join("\t", @$f) eq "geneA\tgeneB\trelationship";
            die "$where: relationship must be paralog or parent_pseudogene\n"
                unless $f->[2] =~ /\A(?:paralog|parent_pseudogene)\z/;
            my $key = $self->_key(@$f[0,1]);
            $self->{labels}{$key}{$f->[2]} = 1 if defined $key;
        });
    }
    if ($self->{common_mapping}) {
        $self->_read($self->{common_mapping}, sub {
            my ($f, $where) = @_;
            die "$where: expected geneA, geneB, count\n" unless @$f == 3;
            return if join("\t", @$f) eq "geneA\tgeneB\tcount";
            die "$where: count must be a nonnegative integer\n" unless $f->[2] =~ /\A\d+\z/;
            my $key = $self->_key(@$f[0,1]);
            return unless defined $key;
            # Do not add reversed pairs or aliases: these describe the same reads.
            die "$where: conflicting counts for $key\n"
                if exists $self->{counts}{$key} && $self->{counts}{$key} != $f->[2];
            $self->{counts}{$key} = 0 + $f->[2];
        });
    }
    return $self;
}

sub enabled {
    my ($self) = @_;
    return $self->{pairs} || $self->{common_mapping};
}

sub columns {
    return qw(homology_labels homology_pairs common_mapping_reads common_mapping_pairs
              homology_source common_mapping_source);
}

sub _read {
    my ($self, $path, $callback) = @_;
    die "Invalid evidence path\n" if $path =~ /[\t\r\n]/;
    open(my $fh, '<', $path) or die "Cannot open homology evidence $path: $!\n";
    while (my $line = <$fh>) {
        $line =~ s/[\r\n]+\z//;
        next if $line =~ /\A\s*(?:#|\z)/;
        my @fields = split(/\t/, $line, -1);
        die "$path line $.: empty or padded field\n" if grep { !length($_) || /\A\s|\s\z/ } @fields;
        $callback->(\@fields, "$path line $.");
    }
    close($fh) or die "Cannot close $path: $!\n";
}

sub _gene {
    my ($self, $gene) = @_;
    return exists $self->{map}{$gene} ? $self->{map}{$gene} : $gene;
}

sub _key {
    my ($self, $a, $b) = @_;
    ($a, $b) = map { $self->_gene($_) } ($a, $b);
    return if $a eq $b || $a eq 'NA' || $b eq 'NA' || !$a || !$b;
    return join(':', sort($a, $b));
}

sub annotate {
    my ($self, $gene_a, $gene_b) = @_;
    my (%labels, %matches, %counts, %seen);
    for my $a (split(/[,|]/, $gene_a // '')) {
        for my $b (split(/[,|]/, $gene_b // '')) {
            my $key = $self->_key($a, $b);
            next unless defined $key;
            next if $seen{$key}++;
            if (exists $self->{labels}{$key}) {
                $labels{$_} = 1 for keys %{$self->{labels}{$key}};
                $matches{$key} = 1;
            }
            $counts{$key} = $self->{counts}{$key} if exists $self->{counts}{$key};
        }
    }
    # Maximum over alternative gene assignments; never sum potentially overlapping reads.
    my @values = sort { $b <=> $a } values %counts;
    return [
        %labels ? join(',', sort keys %labels) : ($self->{pairs} ? 'none' : 'NA'),
        %matches ? join(',', sort keys %matches) : 'NA',
        @values ? $values[0] : 'NA',
        %counts ? join(',', map { "$_=$counts{$_}" } sort keys %counts) : 'NA',
        $self->{pairs} || 'NA', $self->{common_mapping} || 'NA',
    ];
}
1;
