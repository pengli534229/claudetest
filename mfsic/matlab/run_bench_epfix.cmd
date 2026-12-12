@echo off
cd /d C:\Users\pengl\glsic3\matlab
set MF_WORKERS=16
set BN_FMIN=600
set BN_FMAX=600
set BN_DETS=LMMSE;EP T=5;EP T=5 clip8;EP T=5 vrel0.1;EP T=5 vrel0.1 clip8;EP T=5 vrel0.3;EP T=5 vrel0.3 clip8;EP T=2
set BN_RHO=0.5
set BN_EBN0=6:1:9
set BN_TAG=epfix_rho0.5
matlab -batch run_bench > epfix_rho0.5.log 2>&1
set BN_RHO=0.7
set BN_EBN0=10:1:14
set BN_TAG=epfix_rho0.7
matlab -batch run_bench > epfix_rho0.7.log 2>&1
echo done > epfix.done
