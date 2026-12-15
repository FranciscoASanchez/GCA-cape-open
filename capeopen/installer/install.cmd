@echo off
rem Installs the GCA-EoS CAPE-OPEN property package for the current user (no administrator rights needed):
rem copies the package to %LOCALAPPDATA%\GCA-EoS and registers it with COBIA (and COM through COMBIA).
rem Run by GCA-EoS-setup.exe from the folder where it extracts its files.
setlocal
rem The self-extractor may be a 32-bit process: run again with the 64-bit cmd (the package is 64-bit)
if defined PROCESSOR_ARCHITEW6432 if exist "%SystemRoot%\Sysnative\cmd.exe" (
    "%SystemRoot%\Sysnative\cmd.exe" /c "%~f0"
    exit /b
)
cd /d "%~dp0"
set "DEST=%LOCALAPPDATA%\GCA-EoS"
set "COMMON=%CommonProgramW6432%"
if not defined COMMON set "COMMON=%CommonProgramFiles%"
set "REG=%COMMON%\CAPE-OPEN Laboratories Network\COBIA\cobiaRegister.exe"

echo GCA-EoS CAPE-OPEN property package
echo.
if not exist "%REG%" (
    echo The COBIA runtime of CO-LaN is not installed ^(not found: %REG%^).
    echo Install it first ^(free, from the CAPE-OPEN Laboratories Network: colan.org^) and run this setup again.
    echo.
    pause
    exit /b 1
)

rem a previous installation: unregister it (the files may be replaced)
if exist "%DEST%\GCAEoS_CAPEOPEN.dll" "%REG%" -u "%DEST%\GCAEoS_CAPEOPEN.dll" >nul 2>&1

if not exist "%DEST%\data" mkdir "%DEST%\data"
set FAIL=
for %%f in (GCAEoS_CAPEOPEN.dll gcaeos.dll uninstall.cmd README.txt) do (
    copy /y "%%f" "%DEST%\" >nul || set FAIL=1
)
for %%f in (FOR010.DAT FOR011.DAT FOR012.DAT FOR013.DAT FOR014.DAT FOR015.DAT compounds.csv) do (
    copy /y "%%f" "%DEST%\data\" >nul || set FAIL=1
)
if defined FAIL (
    echo Some files could not be copied to %DEST%.
    echo If a simulator ^(COCO, ChemSep, DWSIM^) is open, close it and run this setup again.
    echo.
    pause
    exit /b 1
)

"%REG%" "%DEST%\GCAEoS_CAPEOPEN.dll"
if errorlevel 1 (
    echo.
    echo Registration with COBIA failed ^(see the message above^).
    pause
    exit /b 1
)

rem entry in "Apps and features" of the current user
set "UKEY=HKCU\Software\Microsoft\Windows\CurrentVersion\Uninstall\GCA-EoS-CAPE-OPEN"
reg add "%UKEY%" /f /v DisplayName /d "GCA-EoS CAPE-OPEN property package" >nul
reg add "%UKEY%" /f /v DisplayVersion /d "@VERSION@" >nul
reg add "%UKEY%" /f /v InstallLocation /d "%DEST%" >nul
reg add "%UKEY%" /f /v UninstallString /d "\"%SystemRoot%\System32\cmd.exe\" /c \"%DEST%\uninstall.cmd\"" >nul
reg add "%UKEY%" /f /v NoModify /t REG_DWORD /d 1 >nul
reg add "%UKEY%" /f /v NoRepair /t REG_DWORD /d 1 >nul

echo.
echo Installed in %DEST% (version @VERSION@).
echo In COCO the package appears as "GCA-EoS" among the property packages.
echo To update the compound database later, replace the files of %DEST%\data.
echo.
pause
