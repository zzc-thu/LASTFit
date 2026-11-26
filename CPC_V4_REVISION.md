# CPC v4 active source and computation

Baseline: dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13.
Root src/tests/tools now contain the validated projected implicit-system repair.
The legacy parent is retained locally, not the active source. The shared raw
nonlinear/AD kernels and generic GMRES algorithm are unchanged by this repair.
Boundary rows in implicit RHS/action are selected consistently. The default
Krylov budget remains 10-by-2; coarse/fine inputs explicitly select 40-by-4,
with unchanged relative tolerance 0.1. See verification/cpc_v4 for evidence.
The 13-configuration, 234-threshold, 12-MPI-comparison final suite passed.
These bounded software tests do not certify steady production convergence.

Coarse 51x31x20 and fine 201x121x20 are resumed concurrently, four MPI ranks
each on disjoint physical cores. Their parallel_np04 folders include inputs,
native interpolated initial files, source ZIP and the exact two executables.
The original published 101x61x20 medium solution is retained, not marched.
Its native field exactly matches the paper temperature/heat-flux source;
the older wall-pressure curve is separately archived. A newly verified
same-operator medium fixed point or formal three-grid GCI is not claimed.

Current plan: revisions/cpc_v4/revision/current_execution_plan.json.
Master: revisions/cpc_v4/revision/run_cylinder_parallel_study.py.
Runtime progress is local; LIVE_COMPUTE_SNAPSHOT.json describes frozen ended
jobs only. Never run a second master on the same progress directory.
Only after real coarse/fine acceptance may comparison and word-level red
manuscript/Chinese response drafts be generated. PDF visual review remains
required. The existing paper snapshot and reviewer completion count are not
advanced by preparation or pilot calculations. Linux execution is unverified.
Historical frequencies, sampling frames and FFT data remain unchanged.
