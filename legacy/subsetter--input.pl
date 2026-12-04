#!/usr/bin/perl -w
$| = 1;


open STDERR, '>/dev/null';


#1       sequence.seq id
#2       sequence.functionality
#3       sequence.V-GENE and allele
#4       sequence.V-REGION.score
#5       sequence.V-REGION.id %
#6       sequence.V-REGION.id % (with ins/del events)
#7       sequence.V-REGION.id nt
#8       sequence.V-REGION.id nt (with ins/del events)
#9       sequence.J-GENE and allele
#10      sequence.J-REGION.score
#11      sequence.J-REGION.id %
#12      sequence.J-REGION.id nt
#13      sequence.D-GENE and allele
#14      sequence.D-REGION.reading frame
#15      sequence.CDR1-IMGT.len
#16      sequence.CDR2-IMGT.len
#17      sequence.CDR3-IMGT.len
#18      sequence.CDR-IMGT.lens
#19      sequence.FR-IMGT.lens
#20      sequence.JUNCTION.aa seq
#21      sequence.JUNCTION.frame
#22      sequence.orientation
#23      sequence.functionality comment
#24      sequence.V-REGION.potential ins/del
#25      sequence.V-REGION.insertions
#26      sequence.V-REGION.deletions
#27      sequence.J-GENE and allele comment
#28      sequence.date
#29      sequence.IMGT/V-QUEST programme version
#30      sequence.IMGT/V-QUEST reference directory release
#31      sequence.species
#32      sequence.receptor type or locus
#33      sequence.IMGT directory reference set
#34      sequence.search for insertions and deletions
if (defined($ARGV[1])) {
    open (ANNOTATION, $ARGV[1]);
    while (<ANNOTATION>) {
        chomp;
        if (/\w/ && (tr/\t/\t/) == 1) {
            @split_annotation = split(/\t/);
            $annotation{$split_annotation[0]} = $split_annotation[1];
        }
    }
    close ANNOTATION;
}

$aa2ignore = 2;
open (FILE0, $ARGV[0]);
open (CDR3AASEQ, ">$ARGV[0].ign$aa2ignore.board");
open (ORIGCDR3AASEQ, ">$ARGV[0].orig.board");
while (<FILE0>) {
    chomp;
    if (/^sequence\.seq id/) {
        @header = split(/\t/);
    } elsif (/\w/) {
        @data = split(/\t/);
        for ($i=0;$i<scalar(@header);$i++) {
            $annotated{$header[$i]} = $data[$i];
        }    
#        $label = ">$annotated{''}\t$diagnosis\t$ighv\t$ighd\t$ighj\t$pcimgt\t$frame\t$cdr3len";
        if ($annotated{'sequence.V-REGION.id %'} >= $annotated{'sequence.V-REGION.id % (with ins/del events)'}) {
            $idpc = $annotated{'sequence.V-REGION.id %'};
        } else {
            $idpc = $annotated{'sequence.V-REGION.id % (with ins/del events)'};
        }
        unless (defined($annotation{$annotated{'sequence.seq id'}})) {
            $annotation{$annotated{'sequence.seq id'}} = 'UNK';
        }
        $label = ">$annotated{'sequence.seq id'}\t$annotation{$annotated{'sequence.seq id'}}\t$annotated{'sequence.V-GENE and allele'}\t$annotated{'sequence.D-GENE and allele'}\t$annotated{'sequence.J-GENE and allele'}\t$idpc\t$annotated{'sequence.JUNCTION.frame'}\t$annotated{'sequence.CDR3-IMGT.len'}";
        $cdr3aaseq  = $annotated{'sequence.JUNCTION.aa seq'};
        $cdr3aaseq  =~ s/ //g;
        if ($cdr3aaseq =~ /\w/) {
            print ORIGCDR3AASEQ "$label\n$cdr3aaseq\n";
        }
        $subcdr3aaseq = substr $cdr3aaseq,$aa2ignore/2,-$aa2ignore/2;
        if ($subcdr3aaseq =~ /\w/) {
            print CDR3AASEQ "$label\n$subcdr3aaseq\n";
        }
    }
}
close ORIGCDR3AASEQ;
close CDR3AASEQ;

#my $convert1 = `perl $methoddir/convert.pl $ARGV[0].ign$args[0].board 1 > $ARGV[0].ign$args[0].dat`;
#my $convert21 = `perl $methoddir/convert.pl $ARGV[0].ign$args[0].board 21 > $ARGV[0].ign$args[0].board4nrgrep`;
open (FASTA, "$ARGV[0].ign$aa2ignore.board") || die "Cannot read $ARGV[0].ign$aa2ignore.board";
open (DAT, ">$ARGV[0].ign$aa2ignore.dat") || die "Cannot create $ARGV[0].ign$aa2ignore.dat";
$index = 0;
while (<FASTA>) {
    chomp;
    if (/^>/) {
        $_ =~ s/^\>+//g;
        $_ =~ s/ +/_/g;
        $_ =~ s/[^A-Za-z0-9]/_/g;
        if ( $check != 0 ) { print DAT "\n"; }	# avoiding printing \n with the first label line			
        print DAT ">$_" . " $index\n";
        ++$index;
        ++$check;
    } else {
        print DAT;
    }
}
print DAT "\n";
close DAT;
close FASTA;

open (FASTA, "$ARGV[0].ign$aa2ignore.board") || die "Cannot read $ARGV[0].ign$aa2ignore.board";
open (BOARD4NRGREP, ">$ARGV[0].ign$aa2ignore.board4nrgrep") || die "Cannot create $ARGV[0].ign$aa2ignore.board4nrgrep";
$check = 0;
while (<FASTA>) {
    chomp;
    if (/^>/) {
        $_ =~ s/[\r\f]//g;			
        if ( $check != 0 ) { print BOARD4NRGREP "\n"; }	# avoiding printing \n with the first label line
        print BOARD4NRGREP "$_" . "\@";
        ++$check;
    } else {
        $_ = uc($_);
        $_ =~ s/[\r\f]//g;			
        $_ =~ s/[^A,R,N,D,C,Q,E,G,H,I,L,K,M,F,P,S,T,W,Y,V,X,x]//g;
        print BOARD4NRGREP $_;
    }
}
print BOARD4NRGREP "\n";
close BOARD4NRGREP;
close FASTA;

exit;
