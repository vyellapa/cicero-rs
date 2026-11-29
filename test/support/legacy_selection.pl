#!/usr/bin/env perl
# Compatibility reference only; not used by the CICERO runtime.
use strict;
use warnings;
use Getopt::Long;
use Bio::DB::Sam;
use CiceroSCValidator;
use CiceroUtil qw(prepare_reads_file);
my ($bam,$fasta,$output,$chrom,$site,$clip);
my ($paired,$rmdup,$mates,$minimum,$length,$shift,$gap,$fix,$unmapped)=(1,0,1,2,5,3,0,0,1000);
GetOptions('bam=s'=>\$bam,'fasta=s'=>\$fasta,'output=s'=>\$output,'chrom=s'=>\$chrom,
 'site=i'=>\$site,'clip=i'=>\$clip,'paired=i'=>\$paired,'rmdup=i'=>\$rmdup,'mates=i'=>\$mates,
 'minimum=i'=>\$minimum,'length=i'=>\$length,'shift=i'=>\$shift,'gap=i'=>\$gap,'fix=i'=>\$fix,'unmapped=f'=>\$unmapped) or die;
my $sam=Bio::DB::Sam->new(-bam=>$bam,-fasta=>$fasta);
my $validator=CiceroSCValidator->new();
$validator->remove_validator('strand_validator') unless $paired;
prepare_reads_file(-OUT=>$output,-SAM=>$sam,-CHR=>$chrom,-POS=>$site,-CLIP=>$clip,
 -VALIDATOR=>$validator,-PAIRED=>$paired,-RMDUP=>$rmdup,-MIN_SC=>$minimum,-MIN_SC_LEN=>$length,
 -SC_SHIFT=>$shift,-GAP_SIZE=>$gap,-FIXSC=>$fix,-UNMAPPED_CUTOFF=>$unmapped,-MATE=>$mates);
