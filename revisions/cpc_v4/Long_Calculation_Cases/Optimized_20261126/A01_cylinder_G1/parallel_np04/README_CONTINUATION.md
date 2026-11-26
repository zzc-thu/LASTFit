# Four-rank continuation input

This directory is the active four-MPI-rank case. The parent case's original
two-rank input is historical and must not be used to load this checkpoint.
interpolated_initial_01 contains the medium-derived physical field, exactly
repartitioned to four ranks; its report lists native file SHA256 values.
The ongoing run resumes its later saved checkpoint, not the initial guess.
bin contains the exact optimized solver and acceptance probe. The source ZIP
contains the validated child source, tests, build tools and source manifest.

From the CPC v4 revision root, the authorized controller is:
E:/Tools/Python312/python.exe -X utf8 -B -S revision/run_cylinder_parallel_study.py
Only one master may run for this study. It already coordinates coarse/fine
workers, restart paths, four-rank pinning, isolated batches and acceptance.
Do not launch an extra copy while progress.json reports an active master.
For a separate manual run, first copy the four-rank native flow/shock files
to a fresh RESU directory; never read the parent's two-rank RESU with this
Config. Save all outputs separately. Current GMRES budget is explicitly
40 dimensions by 4 restarts, with unchanged relative tolerance 0.1.

Input preparation and successful short steps are not convergence evidence.
The original medium solution remains read-only, without new time integration.
Historical forcing frequencies, frames and FFT products are unchanged.
