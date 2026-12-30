@echo off
setlocal
cd /d "%~dp0"
python run_fhn_new_sample.py --Da 1 --Db 30 --alpha 0.05 --beta 2 --width 50 --steps 20000 --seed 20261121 --out NEW_FHN_CONVERGENCE_RESULTS
if errorlevel 1 (
  echo.
  echo The run failed. Check that numpy, numba and matplotlib are installed.
  exit /b 1
)
echo.
echo Finished. See NEW_FHN_CONVERGENCE_RESULTS\comparisons.csv
endlocal
