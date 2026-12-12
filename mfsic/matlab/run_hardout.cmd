@echo off
cd /d C:\Users\pengl\glsic3\matlab
set MF_WORKERS=6
set HO_VMAX=200000
set HO_MINERR=300
set HO_TAG=hardout
matlab -batch run_hardout > hardout.log 2>&1
echo done > hardout.done
