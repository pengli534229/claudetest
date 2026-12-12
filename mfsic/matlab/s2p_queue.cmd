@echo off
cd /d C:\Users\pengl\glsic2\matlab
powershell -NoProfile -Command "Wait-Process -Id 20088 -ErrorAction SilentlyContinue"
set MF_WORKERS=6
set IDD_EBN0=-5:1:1
set IDD_FMAX=2000
matlab -batch run_idd_s2 > s2p.log 2>&1
