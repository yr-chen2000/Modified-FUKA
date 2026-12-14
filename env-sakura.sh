# Source from Bash on Sakura before building or running the solver.
module purge
module load gcc/11 boost/1.74 gsl/2.4 impi/2021.3 fftw-mpi/3.3.10 mkl/2021.3 anaconda/3/2020.02
export HOME_KADATH="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
export GSL_ROOT_DIR="$GSL_HOME" BOOST_ROOT="$BOOST_HOME"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export I_MPI_PIN_RESPECT_CPUSET=1 KADATH_PAR_RESIDUAL=1
