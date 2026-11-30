@echo off
REM corrMSI launcher - see README.md
REM   corrmsi.bat check        <processing.yaml | stats_report.yaml>
REM   corrmsi.bat processing   <processing.yaml>
REM   corrmsi.bat stats_report <stats_report.yaml> [--input-dir RUN_FOLDER]
REM   (pipeline / report still work as older names for processing / stats_report)
REM   corrmsi.bat tests
REM Override the environment with CORRMSI_PYTHON / CORRMSI_RSCRIPT if needed.
setlocal
set "CORRMSI_HOME=%~dp0"
if not defined CORRMSI_PYTHON set "CORRMSI_PYTHON=%APPDATA%\mamba\envs\spatial_analysis\python.exe"
if not defined CORRMSI_RSCRIPT set "CORRMSI_RSCRIPT=C:\R\R-4.6.2\bin\Rscript.exe"
if not exist "%CORRMSI_PYTHON%" goto nopython
for %%I in ("%CORRMSI_PYTHON%") do set "ENV_DIR=%%~dpI"
set "PATH=%ENV_DIR%;%ENV_DIR%Library\bin;%ENV_DIR%Scripts;%PATH%"
set "PYTHONPATH=%CORRMSI_HOME%"
set "PYTHONUTF8=1"
set "PYTHONIOENCODING=utf-8"
set "PYTHONDONTWRITEBYTECODE=1"
if not defined NUMBA_CACHE_DIR set "NUMBA_CACHE_DIR=%TEMP%\corrMSI\numba"
"%CORRMSI_PYTHON%" -m corrmsi %* --rscript "%CORRMSI_RSCRIPT%"
exit /b %ERRORLEVEL%
:nopython
echo Python not found: %CORRMSI_PYTHON%
echo Set CORRMSI_PYTHON to the spatial_analysis environment's python.exe
exit /b 2
