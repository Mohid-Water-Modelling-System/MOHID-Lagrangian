@echo off

set build_dir_global=build

echo ----------------------------------------------------------------------
echo      Generating build solutions for MOHID base 1 and 2 libraries
echo ----------------------------------------------------------------------

rem "build_dir" is created to store results or it is cleaned if it already exists
if exist %build_dir_global% del /Q %build_dir_global%\*.*
if not exist %build_dir_global% mkdir %build_dir_global%
cd %build_dir_global%
rem run cmake to build the libs
rem cmake .. -DCMAKE_GENERATOR_PLATFORM=x64 -DCMAKE_BUILD_TYPE="RELEASE" -DCMAKE_GENERATOR_TOOLSET="v143,fortran=ifort"
cmake .. -G "Visual Studio 18 2026" -DCMAKE_GENERATOR_PLATFORM=x64 -DCMAKE_BUILD_TYPE="RELEASE" -DCMAKE_GENERATOR_TOOLSET="v145,fortran=ifx"
cd ..
if not "%ERRORLEVEL%" == "0" goto fail

pause