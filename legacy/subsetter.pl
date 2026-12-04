#!/usr/bin/perl -w

use Getopt::Long;

$| = 1;

$version = localtime((stat($0))[9]);

$USAGE = "
# subsetter - antigen receptor sequence clustering
# Agathangelidis and Darzentas
# $version
# http://bat.infspire.org


USAGE: subsetter.pl

--receptor		-> either 'IG' for Ig / BcR / B-cell or 'TR' for TcR / T-cell
--in			-> V-QUESTion output table

--ide			-> minimum % identity for a link
--sim			-> minimum % similarity for a link
--ignorephylo   	-> ignore phylogenetic relationships

--annotation   		-> sequence annotation

";

use Cwd 'abs_path';
$path = (split "/subsetter.pl",abs_path($0))[0];
############
#$methoddir = '.';
#$platform = 'exe';
#$platform4nrgrep = $platform;

#$methoddir = '/home/sysadmin/igalaxy/tools/bat';
$methoddir = $path;
$platform = 'unix';
#$platform4nrgrep = '101';
$platform4nrgrep = $platform;
############

(my $sec,my $min,my $hour,my $mday,my $mon,my $year,my $wday,my $yday,my $isdst)=localtime(time);
my $timestamp = sprintf "%4d-%02d-%02d %02d:%02d:%02d", $year+1900,$mon+1,$mday,$hour,$min,$sec;

# arg 0: aa to ignore
# arg 1: l
# arg 2: w
# arg 3: k
# arg 4: n
# arg 5: equivalences
# arg 6: identity threshold
# arg 7: similarity threshold
# arg 8: length diff (2)
# arg 9: offset diff (1)
# arg 10: score threshold (0)
# arg 11: cluster link ratio (0)
# arg 12: phylo equivalences
#2
#3
#6
#2
#1
#imgt11.aaequiv
#0.5
#0.7
#0
#0
#0
#0
#subsetter.phyloequivs
$args[0] = 2;
$args[1] = 3;
$args[2] = 6;
$args[3] = 2;
$args[4] = 1;
$args[5] = "$methoddir/imgt11.aaequiv";
$args[6] = 0.5;
$args[7] = 0.7;
$args[8] = 0;
$args[9] = 0;
$args[10] = 0;
$args[11] = 0;
$args[12] = "$methoddir/subsetter.phyloequivs";

my $options_res = GetOptions(
    "pass:s"        =>  \$pass,
    "receptor:s"    =>  \$receptor,
    "in:s"          =>  \$in,
    "ide:s"         =>  \$ide,
    "sim:s"         =>  \$sim,
    "ignorephylo!"  =>  \$ignorephylo,
    "annotation:s"  =>  \$annotation,
    "out_table:s"   =>  \$out_table
    );

unless ($in && $receptor) {
    die $USAGE;
}

$pass = 'zonk';
if ($pass ne 'zonk') {
    print "(!) invalid passphrase - exiting\n\n"; exit;
}

if ($receptor eq 'TR' || $ignorephylo) {
    $args[12] = '';
}
if (defined($ide)) {
    $args[6] = $ide;
}
if (defined($sim)) {
    $args[7] = $sim;
}
unless (defined($annotation)) {
    $annotation = '';
}
unless (defined($out_table)) {
    $out_table = "$in.ss.table";
}

open STDERR, '>/dev/null';

#print "dealing with the input\n";
my $input = `perl $methoddir/subsetter--input.pl $in $annotation`;
$status = $? >> 8;
unless ($status==0) {
    print "\n(!) error at input\n$input\n"; die;
}

#print "running TEIRESIAS and going through patterns\n";
#print "<pausing until you press a key>"; $pause = <STDIN>; print "\n";
#unless (-e "$in.ign$args[0].thr") {
    $c = $args[1] - 1;
    my $teiresias_char = `$methoddir/teiresias_char.$platform -i$in.ign$args[0].dat -o$in.ign$args[0].thr -l$args[1] -c$c -k$args[3] -w$args[2] -n$args[4] -v -b$args[5]`;
    #print "$methoddir/teiresias_char.exe -i$in.ign$args[0].dat -o$in.ign$args[0].thr -l$args[1] -c$c -k$args[3] -w$args[2] -n$args[4] -v -b$args[5]\n";
    $status = $? >> 8;
    unless ($status==0) {
        print "\n(!) error at teiresias_char\n$teiresias_char\n"; die;
    }
#} else {
    #print "\toutput exists - skipped...\n";
#}
#$patterns = `grep -c -v '#' $in.ign$args[0].thr`; chomp $patterns;
#unless (-e "$in.ign$args[0].thr.hits") {
    my $nrgrep = `perl $methoddir/subsetter--nrgrep.pl $in.ign$args[0].thr $in.ign$args[0].board4nrgrep $args[6] $args[7] $methoddir $platform4nrgrep`;
    $status = $? >> 8;
    unless ($status==0) {
        print "\n(!) error at nrgrep\n$nrgrep\n"; die;
    }
#} else {
    #print "\toutput exists - skipped...\n";
#}
$flt_patterns = `grep -c '^#' $in.ign$args[0].thr.hits`; chomp $flt_patterns;
#print "\tpatterns:$patterns\tfiltered patterns:$flt_patterns\n";
if ($flt_patterns == 0) {
    print "(!) no patterns to look at... maybe try more relaxed parameters - exiting\n\n"; exit;
}
#print "clustering\n";
my $pairs = `perl $methoddir/subsetter--pairs.pl $in.ign$args[0].thr.hits $in.orig.board $args[6] $args[7] $args[0] $args[8] $args[9] $args[12]`;
$status = $? >> 8;
unless ($status==0) {
    print "\n(!) error at pairs\t$pairs\n"; die;
}
my $clustering = `perl $methoddir/subsetter--clustering.pl $in.ign$args[0].thr.hits.ide$args[6]sim$args[7].pairs.layout $in.orig.board $args[10] $args[11]`;
$status = $? >> 8;
unless ($status==0) {
    print "\n(!) error at clustering\n$clustering\n"; die;
}
my $cp = `cp $in.ign$args[0].thr.hits.ide$args[6]sim$args[7].pairs.layout.$args[10].ratio$args[11].lite.clusters.table $out_table`;
#print "done\n";

exit;
