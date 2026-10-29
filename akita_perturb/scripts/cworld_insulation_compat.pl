#!/usr/bin/env perl
# Benchmark-only compatibility for CWorld's undefined boundary summaries.
use strict;
use warnings;
use Cwd qw(abs_path);
use cworld::dekker ();

my $script = shift @ARGV or die "Usage: $0 matrix2insulation.pl [arguments]\n";
$script = abs_path($script) or die "Cannot resolve CWorld script: $script\n";
my $original_list_stats = \&cworld::dekker::listStats;
{
    no warnings 'redefine';
    # Install before the vendor script imports listStats into main. Empty input
    # is valid only for the direct boundary-summary calls in that script.
    *cworld::dekker::listStats = sub ($;$) {
        my @site = caller(0);
        my @parent = caller(1);
        if (@_ == 1 && ref($_[0]) eq 'ARRAY' && @{$_[0]} == 0
            && $site[1] eq $script
            && defined($parent[3]) && $parent[3] eq 'main::detectInsulationBoundaries') {
            return { map { $_ => 'NA' }
                qw(mean median variance stdev iqr iqrMean iqrStdev iqrVariance) };
        }
        goto &$original_list_stats;
    };
}

# CWorld derives its R resource path and CLI comment from $0. Keep its original
# path and arguments, and let explicit vendor exits retain their exit status.
$0 = $script;
my $result = do $script;
die $@ if $@;
die "Could not execute CWorld script [$script]: $!\n" unless defined $result;
