#!/bin/bash
##SBATCH --partition=general-gpu                   # Name of Partition
#SBATCH --account=jan14002
#SBATCH --partition=priority
##SBATCH --qos=me_epyc
#SBATCH --qos=jan14002
#SBATCH --ntasks=8                             # Maximum CPU cores for job
#SBATCH --nodes=1                              # Ensure all cores are from the same node
##SBATCH --nodelist=gpu[13]
#SBATCH --constraint=cpuonly,epyc128
#SBATCH --time=0-10:00:00
##SBATCH --cpus-per-tasks=2
#SBATCH --mem=8G

# This is the template batch script for running a pre-compiled
# The following lines set up the LSDYNA environment
# Run LSDYNA 
# NOTE: you have to put in your input file name
# Set license type and LM server
#module add pre-module ##this #SBATCH -C epyc128          				  # --constraint, want an Epyc 128-core node
#module add post-module
#module load python/3.10.5
#module load pycharm/2022.3.1
module load ansys-2023R2-lsdyna
#module load intel/oneapi/2022.3
#module add intelics
#module add ls-dyna/R10
# Attempt to locate anssh.ini...

#ANSYSPATH="/gpfs/sharedfs1/admin/hpc2.0/apps/ansys/2023R2-test/ansys_inc/v232/ansys/bin"
#ANSYSROOT="/gpfs/sharedfs1/admin/hpc2.0/apps/ansys/2023R2-test/ansys_inc/v232"
#pgm=${0##*/}            ## remove path like basename
#calldir=${0%%/${pgm}}   ## this strips off the program name leaving PATH
#alldir=$ANSYSPATH 		##
#. "${calldir}/ansset.ini"
#. "${calldir}/anssh.ini"
export WHICHANSCRIPT="lsdyna" 
export LSTC_LICENSE="ansys"
#export LSTC_LICENSE_SERVER="10:127.0.0.1" /gpfs/sharedfs1/admin/hpc2.0/apps/ansys/2023R1/v231/commonfiles/MPI/Intel/2021.6.0/linx64/bin/
# Add the LS-DYNA executables to the PATH
# Add the MPI executables and libs to the PATH / LD_LIBRARY_PATH
# Depending on ANSYS version the MPI paths may require changing.
#export PATH:$ANSYSROOT/commonfiles/MPI/Intel/2021.6.0/linx64/bin/:$PATH
#export LD_LIBRARY_PATH=$ANSYSROOT/commonfiles/MPI/Intel/2021.6.0/linx64/lib/:$LD_LIBRARY_PATH
# Setup my variables
#
# lsdyna_sp.e is for LS-DYNA single precision.
# lsdyna_dp.e is for LS-DYNA double precision.


#SOLVER=/home/tan22006/phucmap/usermat/lsdyna
MPP="mpiexec"
#SOLVER="/gpfs/sharedfs1/admin/hpc2.0/apps/ansys/2023R2-test/ansys_inc/v232/ansys/bin/linx64/usermat/lsdyna"
#SOLVER="/home/tan22006/phucmap/ls-dyna_smp_d_R14_0_0_x64_centos79_ifort190/usermat/lsdyna"
currdir=$( pwd )
SOLVER="/home/tan22006/ansysinstallations/2023R2-test/ansys_inc/v232/ansys/bin/linx64/usermat_nonlinear_explicit/lsdyna"
INPUT="/home/tan22006/Tony_Nguyen/LS_DYNA/GPTO_DFM_sensitivity/Cantilever_Beam_2D.k"
MEMORY=8M
CPU=8
#chmod +x $SOLVER
#echo " Executing $SOLVER i=$INPUT ncpu=$CPU"
echo " Executing $SOLVER i=$INPUT ncpu=$CPU"
eval "$SOLVER i=$INPUT memory=$MEMORY ncpu=$CPU"
#lsdyna_dp.e i=$INPUT

