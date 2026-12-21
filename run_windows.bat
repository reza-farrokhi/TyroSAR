@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "PYTHONUTF8=1"
set "TYROSAR_EXIT=1"

pushd "%~dp0" >nul 2>&1
if errorlevel 1 goto cannot_open_folder
set "TYROSAR_ROOT=%CD%"
set "TYROSAR_PYTHON=%TYROSAR_ROOT%\.venv\Scripts\python.exe"

rem Check all package files before creating an environment or running pip.
for %%F in ("requirements-lock.txt" "pyproject.toml" "app.py" "src\tyrosar\data_bank.py" "src\tyrosar\bank_ui.py" "data\examples\bank_template.csv" "src\tyrosar\__init__.py" "src\tyrosar\project_store.py" "src\tyrosar\workbench_ui.py" "src\tyrosar\workbench_parts.py" "src\tyrosar\ui_assets\NotoKufiArabic-Regular.ttf" "src\tyrosar\decisions.py" "src\tyrosar\decision_ui.py" "src\tyrosar\decision_diagnostics.py" "configs\decision_support_v0_3.yaml" "data\examples\design_panel_example.csv" "data\examples\assay_input_template.csv") do (
    if not exist "%%~F" (
        echo Required file is missing: "%%~F"
        goto incomplete_package
    )
)

if not exist "%TYROSAR_PYTHON%" (
    py -3.12 -m venv "%TYROSAR_ROOT%\.venv"
    if errorlevel 1 goto python_setup_failed
)

"%TYROSAR_PYTHON%" -m pip install -r "%TYROSAR_ROOT%\requirements-lock.txt"
if errorlevel 1 goto dependencies_failed
"%TYROSAR_PYTHON%" -m pip install --no-deps --no-build-isolation -e "%TYROSAR_ROOT%"
if errorlevel 1 goto package_install_failed
"%TYROSAR_PYTHON%" -m streamlit run "%TYROSAR_ROOT%\app.py"
set "TYROSAR_EXIT=%ERRORLEVEL%"
goto finish

:incomplete_package
echo.
echo The complete program folder must be extracted before installation.
echo Do not run this BAT file directly inside WinRAR, 7-Zip, or a ZIP preview.
echo Extract ALL files to a permanent folder, then open that extracted folder.
echo Run run_windows.bat beside requirements-lock.txt and app.py.
echo Current folder: "%TYROSAR_ROOT%"
echo No dependency installation was attempted.
goto finish

:python_setup_failed
echo.
echo Python environment setup failed. See the error above.
echo Install Python 3.12 with the Windows Python launcher, then try again.
goto finish

:dependencies_failed
echo.
echo Dependency installation failed. Read the pip error above for the cause.
echo A pip update notice is informational and is not itself an error.
goto finish

:package_install_failed
echo.
echo Installing the local TyroSAR package failed. See the error above.
goto finish

:cannot_open_folder
echo Cannot open the program folder.
echo Extract all files to a local folder and run this BAT file there.
pause
exit /b 1

:finish
echo.
pause
popd
exit /b %TYROSAR_EXIT%
