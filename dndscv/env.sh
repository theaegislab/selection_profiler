# Environment for the dndscv analysis on O2: sourced by run_dndscv_o2.sh and its jobs.
module load gcc/14.2.0 python/3.13.1 R/4.4.2
export R_LIBS_USER=${DNDSCV_R_LIB:-/n/data1/hms/dbmi/park/dglodzik/Renvs/dndscv-R-4.4.2/library}
export PYTHON=${PYTHON:-/n/data1/hms/dbmi/park/dglodzik/envs/kmt2c_selection/bin/python}   # requirements.txt: pysam, pandas, matplotlib
