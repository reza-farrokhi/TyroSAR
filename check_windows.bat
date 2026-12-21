@echo off
call "%~dp0run_windows.bat" check
if errorlevel 1 exit /b 1
echo Checks passed. See release_check.json.
pause
