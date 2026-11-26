@echo off
call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat" intel64 vs2022 > environment_setup.log 2>&1
if errorlevel 1 exit /b %errorlevel%
"C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe" -localonly -n 2 native_hifire_grid_light.exe
exit /b %errorlevel%
