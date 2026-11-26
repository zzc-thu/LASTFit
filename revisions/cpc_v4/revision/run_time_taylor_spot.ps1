$ErrorActionPreference='Stop'
$repo=Join-Path (Split-Path -Parent $PSScriptRoot) 'code/LASTFit_implicit_repair'
& (Join-Path $repo 'tools/run_native_suite.ps1') -SuiteName acceptance_time_spot_01 -BuildName build_clean -FixtureSource tests/native_taylor_resolved.f90 -UpstreamDirectionScale 10 -OnlyCases @('model1_low_np1','model4_low_np4')
