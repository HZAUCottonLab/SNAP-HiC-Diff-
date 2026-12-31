# For each decimal string on stdin print the bits of its numeric value, its "%.8f" text, the bits of
# that text read again, and the value printed the way matrix2insulation.pl prints a number.
use strict; use warnings;
while (my $text = <STDIN>) {
    chomp $text;
    my $fixed = sprintf("%.8f", $text);
    my $value = $text + 0;
    my $again = $fixed + 0;
    print join("\t", $text, unpack("H*", pack("d>", $value)), $fixed, unpack("H*", pack("d>", $again)), $value), "\n";
}
