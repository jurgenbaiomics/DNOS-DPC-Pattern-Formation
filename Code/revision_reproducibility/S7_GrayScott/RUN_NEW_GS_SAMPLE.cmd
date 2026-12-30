@echo off
setlocal
cd /d "%~dp0"
python run_gs_new_sample.py --Da 0.16 --Db 0.08 --alpha 0.04 --beta 0.06 --width 50 --steps 5000 --seed 20261121 --out NEW_GS_CONVERGENCE_RESULTS
if errorlevel 1 (
  echo Gray-Scott validation FAILED. Review the error above.
  exit /b 1
)
echo Gray-Scott validation completed. Results in NEW_GS_CONVERGENCE_RESULTS
endlocal
