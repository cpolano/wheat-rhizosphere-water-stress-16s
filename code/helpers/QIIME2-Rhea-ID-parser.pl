#!/usr/bin/env perl

use strict;
use Getopt::Std;

my %opts; getopts('h', \%opts);
my $argc = $#ARGV + 1;
if ( ($argc < 2) || ( $opts{h} ) ) {
	print "\nUSAGE:

$0 TREE.nwk IDs.csv

xxxxxxxxxxxxxxxxxxxxxxxxxxxxx

Output: TREE.IDs.nwk

OPTIONS:

   -h    show this message\n\n";
	exit 1
}

# initializing file handles
my $in_file  = $ARGV[0];
my $out_file = $in_file;
$out_file = $out_file.".nwk";
$out_file =~ s/\.nwk\./\.IDs\./;

my $ID_file = $ARGV[1];

# initializing variables
my $row; my $count = 0;
my @tabs; my %IDs;

# saves the Attributes list
open(my $IDFILE, "<",  $ID_file)  or die "$ID_file reading error: ".$!;
while(1) {
	$row = readline $IDFILE;
	last unless defined $row;
	$row =~ s/\n//; $row =~ s/\r//;
	@tabs = split(/\t/, $row);
	$IDs{$tabs[0]} = $tabs[1];
}
close($IDFILE);

# main loop
open(my $INFILE, "<",  $in_file)  or die "$in_file reading error: ".$!;
open(my $OUTFILE, ">", $out_file) or die "$out_file writing error: ".$!;

$row = readline $INFILE;
last unless defined $row;

foreach my $IDx (keys %IDs) { $row =~ s/$IDx/$IDs{$IDx}/g }
print $OUTFILE $row;

close($OUTFILE);
close($INFILE);


