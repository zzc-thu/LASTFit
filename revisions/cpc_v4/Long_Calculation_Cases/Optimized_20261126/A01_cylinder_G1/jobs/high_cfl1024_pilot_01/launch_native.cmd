@echo off
call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat" intel64 vs2022 > environment_setup.log 2>&1
if errorlevel 1 exit /b %errorlevel%
"C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe" -localonly -n 2 build_optimized_R18_SFSolver.exe
exit /b %errorlevel%
