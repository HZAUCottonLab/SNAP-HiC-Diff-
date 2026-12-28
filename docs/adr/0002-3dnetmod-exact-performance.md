# ADR-0002: Adopt the validated exact-performance 3DNetMod method

## Status

Accepted 2026-10-04, following user approval of the measured implementation.

## Decision

Use the validated Python implementation from scientific-source commit
`f87ce8ab47fba72562ac50189e0ec75413f929ee` in the existing default directory,
`scripts/python3_3dnetmod`. The Snakemake rule and runner already select this
directory through `tad.code_dir`; no new option or dependency is required.

Retain only these production changes:

- Reuse Louvain community indices and their row/column views; preserve block
  reduction order and use an exact, guarded path for all-singleton communities.
- Compute the ARI upper triangle and mirror it; reuse byte-identical partition
  comparisons within one consensus call, preserving selection and tie behavior.
- Locate eligible neighboring boundaries with binary search, preserving the
  original thresholds and tie order and retaining the scan fallback.

Inputs, scientific parameters, seeds, precision, stopping rules and default
process scheduling remain unchanged. ADR-0001's raw/balanced separation and
boundary semantics continue to apply. Existing completed outputs retain their
normal resume behavior; adopting this code does not force a rerun.

## Evidence and scope

The original reference is `7c4dd8a5f785b75bd7844c12c0eeaa2f2b146dcc`.
Three paired full-chromosome cold runs of H1394 balanced 4 kb, HC04_A06,
gave median times of 4221.65 and 1769.06 seconds: **2.386×**, or 58.10% less
time for GPS/MMCP, HSVM and collector. Each pair matched 19241 GPS/MMCP
files, 104 HSVM files, one master domain file and ten final products exactly.
Downstream comparisons used the same frozen remaining-chromosome and 8/20 kb
context. This does not establish the same speedup for every sample or resolution.
The numerical environment is part of this evidence: `env/tad.yaml` leaves
some package versions open, so a newly resolved environment must be checked
again rather than assumed to reproduce the pinned benchmark environment.

The first-5-Mb core-only measurement was 3.484×; it is not the full-chromosome
speedup. The original full-chromosome 3× target was not achieved. Recorded cold
checkpoints and completed-run resume checks also passed. Array checks cover
shape, dtype, NaN positions and non-NaN bytes, including signed zero; they do
not claim equality of NaN payloads or uncaptured random states.

The adoption regression passed on 2026-10-04 in Donau job `40395800` on ARM02:
196 tests, zero failures/errors/skips, 57 existing warnings, 137.92 seconds.
Before and after the suite, all 85 scientific source files, the 15 reference
test/fixture files, and the runner, rule and environment definition matched
the measured implementation. Resource records confirm reqCPU/allocCPU=20,
reqMem/allocMem=128 and limitMem=102400 (raw scheduler fields).
The ARM30 submission `40395769` was cancelled while pending for insufficient
free CPUs. This ARM02 check is an integration regression, not a new performance
measurement. Logs and the independent review are archived under
`tmp/3dnetmod-method-adoption-20261004/`. No scientific computation ran on the
login node.

## Maintenance

Keep exact-result tests alongside the method. They use the fixed Git reference
commits, so the test checkout must include that history (a shallow clone without
those objects is insufficient). Run `python -m pytest test/tad -q` in the
validated numerical environment on a compute node with Python assertions enabled.

Future acceleration must pass strict scientific comparisons before adoption;
reducing seeds, gamma values, precision or output coverage is outside this
decision. Experimental scheduling and compiled backends are not part of this
implementation. Detailed logic and provenance are in the
[implementation note](../performance/3dnetmod-optimization-implementation.md)
and [performance report](../performance/3dnetmod-exact-performance.md).
