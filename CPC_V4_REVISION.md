# CPC v4 revision and current calculation

This branch starts exactly from dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13.
`src` includes the verified shared outlet/polar primal and AD, GCL, implicit
and time-entry repairs. Added portability changes and final steady-state
checkpoint I/O are enumerated in verification/cpc_v4/portability_parent.json.
The final-save I/O change preserves identical Q/XYZ/H/V in a native ten-step
old/new comparison. It does not change nonlinear/AD mathematics or NS/LNS
time-series exports. Linux native execution remains unverified.

Paper and Chinese responses: revisions/cpc_v4/output/Revision_20261126_Nose_Domain.
Figure 8 retains the original mesh/contour; Figure 9 uses only the recovered
30×101×40 nose domain. Red changes are at word/phrase level. Current evidence
supports 18 complete / 11 partial / 2 chiefly computational reviewer items.
No unconverged three-grid values were added to the manuscript.

The latest authorized priority is the cylinder 51×31×20, 101×61×20 and
201×121×20 spatial study. All initial guesses were interpolated/repartitioned
from the archived converged medium field; each must re-converge under the
repaired operator. Independent equation RHS, raw checkpoint boundary
projection, shock velocity/acceleration and additional-iteration changes
are separately checked. Warm interpolation and short pilots are not acceptance.

Current 16-directory input/preparation bundle (not 16 mandatory long runs):
revisions/cpc_v4/Long_Calculation_Cases/Optimized_20261126.
It includes cylinder grids, optional three HIFiRE grids, common-baseflow
NS/LNS designs and later cold performance/scaling inputs. Earlier Required_20261126
directories are retained preparation history. See current_execution_plan.json
and 圆柱三网格执行说明.md in revisions/cpc_v4/revision for the current order.

LIVE_COMPUTE_SNAPSHOT.json lists exactly which ended jobs were copied and
which live/incomplete jobs were excluded. This Git commit is a frozen
snapshot; local continuing checkpoint files are deliberately not copied while
being written. Native exit zero alone is not a steady convergence certificate.
All old frequencies, sampling frames and FFT products remain unchanged.
Private runtime environment and process-pause identity receipts are not included.
