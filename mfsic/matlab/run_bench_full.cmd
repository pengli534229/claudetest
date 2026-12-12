@echo off
cd /d C:\Users\pengl\glsic2\matlab
set MF_WORKERS=16
set BN_EBN0=-1:1:9
set BN_FMAX=1500
for %%R in (0 0.5 0.7) do (
  set BN_RHO=%%R
  matlab -batch run_bench > s1_rho%%R.log 2>&1
)
echo done > s1.done
