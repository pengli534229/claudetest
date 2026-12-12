@echo off
cd /d C:\Users\pengl\glsic2\matlab
powershell -NoProfile -Command "Wait-Process -Id 29572 -ErrorAction SilentlyContinue"
set MF_WORKERS=16
set BN_EBN0=-1:1:9
set BN_FMAX=1500
set BN_DETS=GL-SIC 0.05;GL-SIC 0.01;GL-SIC 0.05 cap2;GL-SIC 0.01 cap2
for %%R in (0 0.5 0.7) do (
  set BN_RHO=%%R
  set BN_TAG=s1cap_rho%%R
  matlab -batch run_bench > s1cap_rho%%R.log 2>&1
)
