#!/bin/bash
# Сетка 870³ (почти вся память Tesla P100) — процессорные версии на целом узле polus-c2.
# Каждая версия — отдельная задача, узел монопольно (-x), каждая конфигурация 2 раза:
#   seq     — база для ускорения;
#   omp     — 1, 2, 4, 8, 16, 20 и 160 нитей (160 = 20 ядер × 8 аппаратных потоков SMT8);
#   mpi     — 1, 2, 4, 8, 16, 20 процессов, каждый привязан к своему ядру;
#   hybrid  — 20 процессов × 2, 4, 8 нитей.
# Запуск из корня репозитория после make:  scripts/polus/big_cpu.sh

N=870
HOST=polus-c2-ib.bmc.hpc.cs.msu.ru

bsub <<JOB
#BSUB -J big_seq
#BSUB -q short
#BSUB -n 1
#BSUB -x
#BSUB -W 00:30
#BSUB -m "$HOST"
#BSUB -o big_seq.%J.out
#BSUB -e big_seq.%J.err
for r in 1 2; do
    ./wave_seq $N 1
    ./wave_seq $N pi
done
JOB

bsub <<JOB
#BSUB -J big_omp
#BSUB -q short
#BSUB -n 1
#BSUB -R "affinity[core(20)]"
#BSUB -x
#BSUB -W 00:30
#BSUB -m "$HOST"
#BSUB -o big_omp.%J.out
#BSUB -e big_omp.%J.err
for t in 1 2 4 8 16 20 160; do
    for r in 1 2; do
        OMP_NUM_THREADS=\$t ./wave_omp $N 1
        OMP_NUM_THREADS=\$t ./wave_omp $N pi
    done
done
JOB

bsub <<JOB
#BSUB -J big_mpi
#BSUB -q short
#BSUB -n 20
#BSUB -R "span[ptile=20] affinity[core(1)]"
#BSUB -x
#BSUB -W 00:30
#BSUB -m "$HOST"
#BSUB -o big_mpi.%J.out
#BSUB -e big_mpi.%J.err
source /polusfs/setenv/setup.SMPI
for P in 1 2 4 8 16 20; do
    for r in 1 2; do
        mpiexec --bind-to core -n \$P ./wave_mpi $N 1
        mpiexec --bind-to core -n \$P ./wave_mpi $N pi
    done
done
JOB

bsub <<JOB
#BSUB -J big_hybrid
#BSUB -q short
#BSUB -n 20
#BSUB -R "span[ptile=20] affinity[core(1)]"
#BSUB -x
#BSUB -W 00:30
#BSUB -m "$HOST"
#BSUB -o big_hybrid.%J.out
#BSUB -e big_hybrid.%J.err
source /polusfs/setenv/setup.SMPI
for t in 2 4 8; do
    for r in 1 2; do
        OMP_NUM_THREADS=\$t mpiexec -n 20 ./wave_hybrid $N 1
        OMP_NUM_THREADS=\$t mpiexec -n 20 ./wave_hybrid $N pi
    done
done
JOB
