#!/usr/bin/perl -w
$| = 1;


open STDERR, '>/dev/null';


$thr_file = $ARGV[0];
$board = $ARGV[1];
$ide = $ARGV[2];
$sim = $ARGV[3];
$platform = $ARGV[5];

$USAGE = "\nUSAGE: subsetter--nrgrep.pl thr_file board_for_nrgrep\n\n";

unless ($thr_file && $board)
{
    die $USAGE;
}

open (BOARD, "$board") || die "Cannot read $board";
while (<BOARD>) {
    chomp;
    if (/^>/) {
	$id = (split " ", $_)[0];
	$seq = (split "\@", $_)[1];
	$lengths{$id} = length($seq);
    }
}
close BOARD;

open (THR_FILE, "$thr_file") || die "Cannot read $thr_file";
open (HITS, ">$thr_file.hits") || die "Cannot create $thr_file.hits";
while (<THR_FILE>) {
    unless (/^\#/) {
        $grep_seqlet = (split " ")[2]; # non-eval
        $pattern4len = $grep_seqlet;
        $pattern4len =~ s/(\[[A-Z\.]*\])/x/g;
        $patternlen = length($pattern4len);
        $#patternarray = -1;
        @patternarray = split(//,$pattern4len);
        $identical = ($pattern4len =~ tr/[A-Z]/i/);
        $equivalent = ($pattern4len =~ tr/x/e/);
        $similar = $identical + $equivalent;
        if ($identical/$patternlen >= $ide && $similar/$patternlen >= $sim) {
            $grep = `$ARGV[4]/nrgrep.$platform -k 1i '@.*$grep_seqlet' $board`;
            $fltgrep = '';
            $fltcount = 0;
            while ($grep =~ s/(>\S+)//) {
                if ($similar/$lengths{$1} >= $sim  && $identical/$lengths{$1} >= $ide) {
                    $fltgrep .= "$1\n";
                    ++$fltcount;
                } 
            }
            if ($fltcount > 1) {
                print HITS "#  $grep_seqlet\n";
                print HITS $fltgrep;
            }
        }
    }    
}
close THR_FILE;
close HITS;

exit;
