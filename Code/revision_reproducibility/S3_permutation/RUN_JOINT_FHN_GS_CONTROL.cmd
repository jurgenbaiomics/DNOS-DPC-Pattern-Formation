@echo off
setlocal
cd /d "%~dp0"
python run_joint_fhn_gs_control.py
python make_supplement_patch.py
pause
