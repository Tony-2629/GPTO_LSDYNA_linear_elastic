#!/bin/bash
# Attempt to locate anssh.ini...
ANSYSPATH="/usr/ansys_inc/v231/ansys/bin1"
pgm=${0##*/}            ## remove path like basename
calldir=${0%%/${pgm}}   ## this strips off the program name leaving PATH
calldir=$ANSYSPATH 		## 
. "${calldir}/ansset.ini"
. "${calldir}/anssh.ini"
export WHICHANSCRIPT=lsdyna
export LSTC_LICENSE=ansys
SOLVER="/data/LS_DYNA/LS_dyna_UMAT/ls-dyna_smp_d_R14_0_0_x64_centos79_ifort190/usermat/lsdyna"
INPUT="/data/LS_DYNA/Sandwich_Panel_3D/GPTO_Sandwich_Panel_3D.k"
CPU=2
echo " Executing $SOLVER i=$INPUT ncpu=$CPU"
eval "$SOLVER i=$INPUT ncpu=$CPU"
