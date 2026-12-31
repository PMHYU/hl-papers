@echo off
setlocal
title Install HL Papers
cd /d "%~dp0"
set "PATH=%SystemRoot%\System32;%PATH%"
if not exist "vendor\ready" call :setup
if not exist "vendor\ready" goto failed
"vendor\python\python.exe" "tools\install.py" %*
if errorlevel 1 goto failed
if "%~1"=="" pause
exit /b 0

:setup
echo Downloading the parts the app needs
if exist "vendor" rmdir /s /q "vendor"
mkdir "vendor\_dl\wv" "vendor\_dl\mj" "vendor\python" "vendor\site" "vendor\webview2"
call :get py.zip https://www.python.org/ftp/python/3.12.10/python-3.12.10-embed-amd64.zip 4acbed6dd1c744b0376e3b1cf57ce906f9dc9e95e68824584c8099a63025a3c3 || exit /b 1
call :get sympy.zip https://files.pythonhosted.org/packages/py3/s/sympy/sympy-1.14.0-py3-none-any.whl e091cc3e99d2141a0ba2847328f5479b05d94a6635cb96148ccb3f34671bd8f5 || exit /b 1
call :get mpmath.zip https://files.pythonhosted.org/packages/py3/m/mpmath/mpmath-1.3.0-py3-none-any.whl a0b2b9fe80bbcd81a6647ff13108738cfb482d481d826cc0e02f5b35e5c88d2c || exit /b 1
call :get wv.zip https://www.nuget.org/api/v2/package/Microsoft.Web.WebView2/1.0.4443.33 a570cb0767db31c525040c4f889aa32cedbd71ff92d5fc2e0e98b85f9530d44b || exit /b 1
call :get mj.tgz https://registry.npmjs.org/mathjax/-/mathjax-3.2.2.tgz 1b9c0a1c44df864e915690558e72adb9cc5203360daefd385084ced3b6c64c09 || exit /b 1
tar -xf "vendor\_dl\py.zip" -C "vendor\python" || exit /b 1
tar -xf "vendor\_dl\sympy.zip" -C "vendor\site" || exit /b 1
tar -xf "vendor\_dl\mpmath.zip" -C "vendor\site" || exit /b 1
tar -xf "vendor\_dl\wv.zip" -C "vendor\_dl\wv" || exit /b 1
tar -xf "vendor\_dl\mj.tgz" -C "vendor\_dl\mj" || exit /b 1
copy /y "vendor\_dl\wv\runtimes\win-x64\native\WebView2Loader.dll" "vendor\webview2\" >nul || exit /b 1
copy /y "vendor\_dl\wv\LICENSE.txt" "vendor\webview2\" >nul || exit /b 1
copy /y "vendor\_dl\mj\package\es5\tex-svg-full.js" "app\ui\mathjax.js" >nul || exit /b 1
rmdir /s /q "vendor\_dl"
echo ok>"vendor\ready"
exit /b 0

:get
curl -fsSL --retry 3 -o "vendor\_dl\%~1" "%~2" || exit /b 1
certutil -hashfile "vendor\_dl\%~1" SHA256 | findstr /i "%~3" >nul && exit /b 0
echo %~1 did not match the expected file.
exit /b 1

:failed
echo.
echo The installation did not finish. Your saved practice is safe.
if "%~1"=="" pause
exit /b 1
