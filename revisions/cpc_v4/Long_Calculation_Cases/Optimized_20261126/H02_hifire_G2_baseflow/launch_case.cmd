@echo off
call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat" intel64 vs2022 >nul
if errorlevel 1 exit /b %errorlevel%
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0run_case.ps1" %*
