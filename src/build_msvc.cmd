@echo off
setlocal
if defined SIEVE_VSDEVCMD (
    call "%SIEVE_VSDEVCMD%" -arch=x64 -host_arch=x64 -no_logo
    if errorlevel 1 exit /b 1
)
if not exist build mkdir build
for %%F in (sieve515 audit515 check_tail515) do (
    cl /O2 /std:c++17 /EHsc /nologo /openmp /fp:strict /Fobuild\%%F.obj /Febuild\%%F.exe %%F.cpp
    if errorlevel 1 exit /b 1
)
exit /b 0
