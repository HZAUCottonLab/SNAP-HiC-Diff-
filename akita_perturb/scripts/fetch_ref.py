#!/usr/bin/env python3
"""Fetch the reference assets Akita needs: CTCF motifs and the ENCODE blacklist."""
import os, subprocess, sys

OUT = os.path.join(os.path.dirname(__file__), "..", "ref")

ASSETS = {
    # JASPAR CTCF motif, used for the insertion perturbation class
    "ctcf_jaspar.meme":
        "https://jaspar.elixir.no/api/v1/matrix/MA0139.1.meme",
    # ENCODE hg38 blacklist, used to drop windows overlapping artefact regions
    "hg38_blacklist.bed.gz":
        "https://www.encodeproject.org/files/ENCFF356LFX/@@download/ENCFF356LFX.bed.gz",
}


def main():
    os.makedirs(OUT, exist_ok=True)
    for name, url in ASSETS.items():
        dst = os.path.join(OUT, name)
        if os.path.exists(dst) and os.path.getsize(dst) > 0:
            print(f"[skip] {name}")
            continue
        print(f"[get ] {name}")
        subprocess.run(["curl", "-sL", "--retry", "5", "--max-time", "300",
                        "-o", dst, url], check=True)
        print(f"[ok  ] {name} {os.path.getsize(dst)} bytes")


if __name__ == "__main__":
    main()
