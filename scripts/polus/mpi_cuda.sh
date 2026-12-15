#!/bin/bash
# MPI + CUDA на сетке 870³: 1 и 2 Tesla P100 (в узле Polus две карты), каждая конфигурация 2 раза.
# -gpu "num=2:mode=exclusive_process" — обе карты узла наши; процесс с номером r на узле берёт карту r.
# Запуск из корня репозитория после make mpi_cuda:  scripts/polus/mpi_cuda.sh

bsub <<JOB
#BSUB -J mpi_cuda
#BSUB -q short
#BSUB -n 2
#BSUB -R "span[ptile=2] affinity[core(1)]"
#BSUB -gpu "num=2:mode=exclusive_process"
#BSUB -W 00:30
#BSUB -m "polus-c2-ib.bmc.hpc.cs.msu.ru polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -o mpi_cuda.%J.out
#BSUB -e mpi_cuda.%J.err
source /polusfs/setenv/setup.SMPI
for P in 1 2; do
    for r in 1 2; do
        mpiexec -n \$P ./wave_mpi_cuda 870 1
        mpiexec -n \$P ./wave_mpi_cuda 870 pi
    done
done
JOB
