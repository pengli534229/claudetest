@echo off
cd /d C:\Users\pengl\glsic2\matlab
set MF_WORKERS=16
set BN_EBN0=10:1:14
set BN_FMAX=1500
set BN_RHO=0.7
set BN_TAG=s1_rho0.7_ext
matlab -batch run_bench > s1_rho0.7_ext.log 2>&1
echo done > s1ext.done
