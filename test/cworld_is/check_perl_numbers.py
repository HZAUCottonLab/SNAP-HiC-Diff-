#!/usr/bin/env python3
"""Which rule does the real Perl use to read decimal text: strtod, or its own digit accumulation?

Feeds the texts that `convert_cool_to_cworld.py` can write ("%.6g") to the Perl on PATH and compares
the bits of every value, before and after CWorld's "%.8f" step, with two models. Prints one JSON line.
Exit code 0 when at least one model reproduces every text.
"""
import json
from pathlib import Path
import random
import re
import struct
import subprocess
import sys


def accumulated(text):
    """Perl's my_atof3 for short text: integer part and fraction are read apart, scaled, then added."""
    sign, whole, fraction, exponent = re.fullmatch(r"([+-]?)(\d*)\.?(\d*)(?:[eE]([+-]?\d+))?", text).groups()
    exponent = int(exponent or 0)

    def scaled(digits, power):
        value = float(int(digits or 0))
        return value * 10.0 ** power if power >= 0 else value / 10.0 ** -power
    value = scaled(whole, exponent) + scaled(fraction, exponent - len(fraction))
    return -value if sign == "-" else value


def bits(value):
    return struct.pack(">d", value).hex()


def texts():
    rng = random.Random(20261230)
    values = ["0", "1", "7", "123456", "1e+06", "1.23457e+06", "4.9e-09", "5e-09", "5.1e-09", "1.5e-08", "2.5e-08",
              "3.5e-08", "0.5", "1.5", "2.00001", "99999.5", "1.00001", "1.234565"]
    values += [f"{d}.5e-08" for d in range(1, 10)]                                    # midpoints of "%.8f"
    values += [f"{n / 10:.6g}" + "e-07" for n in range(10, 100)]
    values += ["%.6g" % (n / 1e9) for n in range(5, 100000, 10)]                      # every d...d5e-9
    values += ["%.6g" % rng.uniform(1, 10) for _ in range(20000)]
    values += ["%.6g" % 10 ** rng.uniform(-10, 6) for _ in range(60000)]
    values += ["%.8f" % rng.uniform(1, 1000) for _ in range(20000)]                   # second reading, above 1
    values += ["%.15g" % (rng.randrange(10 ** 14, 10 ** 15) / 10 ** rng.randrange(0, 15)) for _ in range(20000)]
    return list(dict.fromkeys(values))


def main():
    wanted = texts()
    out = subprocess.run(["perl", str(Path(__file__).with_name("perl") / "numbers.pl")], input="\n".join(wanted) + "\n",
                         capture_output=True, text=True, check=True).stdout.splitlines()
    assert len(out) == len(wanted)
    models = {"strtod": float, "accumulated": accumulated}
    wrong = {name: [] for name in models}
    fixed_wrong = {name: [] for name in models}
    differ = printed_wrong = 0
    for text, line in zip(wanted, out):
        shown, value_bits, fixed, again_bits, printed = line.split("\t")
        assert shown == text
        differ += float(text) != accumulated(text)
        printed_wrong += printed != "%.15g" % struct.unpack(">d", bytes.fromhex(value_bits))[0]
        for name, read in models.items():
            if bits(read(text)) != value_bits:
                wrong[name].append(text)
            if "%.8f" % read(text) != fixed or bits(read(fixed)) != again_bits:
                fixed_wrong[name].append(text)
    version = subprocess.run(["perl", "-e", "print $]"], capture_output=True, text=True, check=True).stdout
    report = {"perl": version, "texts": len(wanted), "texts_where_models_differ": differ, "printed_wrong": printed_wrong}
    for name in models:
        report[name] = {"first_reading_wrong": len(wrong[name]), "after_8_decimals_wrong": len(fixed_wrong[name]),
                        "examples": (wrong[name] + fixed_wrong[name])[:5]}
    print(json.dumps(report))
    exact = [name for name in models if not wrong[name] and not fixed_wrong[name]]
    return 0 if exact and differ and not printed_wrong else 1


if __name__ == "__main__":
    sys.exit(main())
