@echo off
rem Protein function prediction dashboard (Windows): double-click, or run from a terminal.
rem First run creates .venv-app and installs app\requirements.txt (a few minutes); later runs start at once.
setlocal
cd /d "%~dp0"

if not exist ".venv-app\Scripts\python.exe" (
  echo Creating the app environment in .venv-app ...
  py -3 -m venv .venv-app 2>nul || python -m venv .venv-app
  if errorlevel 1 (
    echo.
    echo Python 3.10 or newer is required: https://www.python.org/downloads/
    echo Tick "Add python.exe to PATH" during installation, then run this file again.
    pause
    exit /b 1
  )
)

echo Checking packages ...
".venv-app\Scripts\python.exe" -m pip install -q --disable-pip-version-check -r app\requirements.txt
if errorlevel 1 (
  echo Package installation failed, see the messages above.
  pause
  exit /b 1
)

echo.
echo The app opens at http://127.0.0.1:8501  -  close this window to stop it.
start "" cmd /c "timeout /t 5 >nul & start http://127.0.0.1:8501"
".venv-app\Scripts\python.exe" -m streamlit run app\Home.py
pause
