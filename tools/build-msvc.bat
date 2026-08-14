@echo off
setlocal
set ROOT=%~dp0..
set OUT=%ROOT%\build
if not exist "%OUT%" mkdir "%OUT%"

set VCVARS=
if exist "%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe" (
  for /f "usebackq delims=" %%i in (`"%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do (
    if exist "%%i\VC\Auxiliary\Build\vcvars64.bat" set "VCVARS=%%i\VC\Auxiliary\Build\vcvars64.bat"
  )
)
if "%VCVARS%"=="" if exist "%ProgramFiles%\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" (
  set "VCVARS=%ProgramFiles%\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
)
if "%VCVARS%"=="" (
  echo vcvars64.bat not found
  exit /b 1
)

call "%VCVARS%" || exit /b 1
pushd "%OUT%"
cl /nologo /O2 /W4 /EHsc /utf-8 /std:c++17 /LD /openmp /DCPU_CONTACT_BUILD /I"%ROOT%\include" /I"%ROOT%\src" /I"%ROOT%\third_party\ppf" "%ROOT%\src\cpu_contact.cpp" "%ROOT%\src\solver.cpp" /Fe:cpu_contact.dll /link /DLL || exit /b 1
cl /nologo /O2 /W4 /EHsc /utf-8 /std:c++17 /I"%ROOT%\include" "%ROOT%\tests\test_solver.cpp" cpu_contact.lib /Fe:cpu_contact_tests.exe || exit /b 1
cpu_contact_tests.exe || exit /b 1
popd
echo built %OUT%\cpu_contact.dll
endlocal
