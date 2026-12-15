# Сборка на IBM Polus. Перед make:  source /polusfs/setenv/setup.SMPI
#
#   make            — все пять программ
#   make mpi_cuda   — только MPI + CUDA
#   make clean      — удалить собранное
#
# ARCH      — архитектура GPU для nvcc: sm_60 (Tesla P100) или sm_35.
# HOST_COMP — хост-компилятор для nvcc (mpicc — Spectrum MPI поверх IBM xlc_r).
#             mpicc компонует как C, поэтому библиотеки C++ подключаем сами: -lstdc++ -libmc++.
#
# Сборка на своей машине (gcc + Open MPI), только процессорные версии:
#   make seq omp mpi hybrid CXX=g++ MPICXX=mpicxx OPT="-std=c++11 -O3" OMP=-fopenmp

ARCH      = sm_60
HOST_COMP = mpicc

CXX    = xlC_r
MPICXX = mpicxx
OPT    = -std=c++11 -O3 -qarch=pwr8 -qtune=pwr8
OMP    = -qsmp=omp

all: seq omp mpi hybrid mpi_cuda

seq:
	$(CXX) $(OPT) src/wave_seq.cpp -o wave_seq
omp:
	$(CXX) $(OPT) $(OMP) src/wave_omp.cpp -o wave_omp
mpi:
	$(MPICXX) $(OPT) src/wave_mpi.cpp -o wave_mpi
hybrid:
	$(MPICXX) $(OPT) $(OMP) src/wave_hybrid.cpp -o wave_hybrid
mpi_cuda:
	nvcc -std=c++11 -O3 -arch=$(ARCH) -ccbin $(HOST_COMP) src/wave_mpi_cuda.cu -o wave_mpi_cuda -lstdc++ -libmc++

clean:
	rm -f wave_seq wave_omp wave_mpi wave_hybrid wave_mpi_cuda *.out *.err

.PHONY: all seq omp mpi hybrid mpi_cuda clean
