@echo off
rem Uninstalls the GCA-EoS CAPE-OPEN property package of the current user: unregisters it and deletes
rem %LOCALAPPDATA%\GCA-EoS (this file included).
setlocal
if defined PROCESSOR_ARCHITEW6432 if exist "%SystemRoot%\Sysnative\cmd.exe" (
    "%SystemRoot%\Sysnative\cmd.exe" /c "%~f0"
    exit /b
)
set "DEST=%LOCALAPPDATA%\GCA-EoS"
set "COMMON=%CommonProgramW6432%"
if not defined COMMON set "COMMON=%CommonProgramFiles%"
set "REG=%COMMON%\CAPE-OPEN Laboratories Network\COBIA\cobiaRegister.exe"

echo Uninstalling the GCA-EoS CAPE-OPEN property package from %DEST%.
if exist "%REG%" if exist "%DEST%\GCAEoS_CAPEOPEN.dll" "%REG%" -u "%DEST%\GCAEoS_CAPEOPEN.dll"
reg delete "HKCU\Software\Microsoft\Windows\CurrentVersion\Uninstall\GCA-EoS-CAPE-OPEN" /f >nul 2>&1
cd /d "%TEMP%"
echo Done.
pause
rem delete the folder, this file included (the "goto" ends the batch first)
(goto) 2>nul & rmdir /s /q "%DEST%"
