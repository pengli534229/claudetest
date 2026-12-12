@echo off
cd /d C:\Users\pengl\glsic3\matlab
set MF_WORKERS=16
set BN_FMIN=600
set BN_FMAX=600
set BN_DETS=EP T=5;EP T=5 clip8
set BN_RHO=0
set BN_EBN0=-1:1:3
set BN_TAG=epwf_rho0
matlab -batch run_bench > epwf_rho0.log 2>&1
set BN_RHO=0.5
set BN_EBN0=2:1:6
set BN_TAG=epwf_rho0.5
matlab -batch run_bench > epwf_rho0.5.log 2>&1
set BN_RHO=0.7
set BN_EBN0=5:1:10
set BN_TAG=epwf_rho0.7
matlab -batch run_bench > epwf_rho0.7.log 2>&1
echo done > epwf.done
