@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "PYTHONUTF8=1"
set "PYTHONHOME="
set "PYTHONPATH="
pushd "%~dp0" || exit /b 1
set "MODE=run"
if /I "%~1"=="check" set "MODE=check"
if not exist "windows_start.py" goto missing
if exist ".venv\Scripts\python.exe" goto local
where py >nul 2>nul
if errorlevel 1 goto fallback
py -3.12 windows_start.py %MODE%
goto done
:fallback
python windows_start.py %MODE%
goto done
:local
".venv\Scripts\python.exe" windows_start.py %MODE%
goto done
:missing
echo Extract the full TyroSAR ZIP first.
popd
pause
exit /b 1
:done
set "RC=%ERRORLEVEL%"
if not "%RC%"=="0" echo Check Python 3.12 x64 and the errors above.
if not "%RC%"=="0" pause
popd
exit /b %RC%
