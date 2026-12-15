#!/bin/bash
# MPI: 1, 4, 8, 16, 32 процесса, сетки 128³–512³, L = 1 и L = π, по 3 повтора.
# По одной задаче на каждое число процессов. Каждому процессу своё ядро,
# не больше 16 процессов на узел: 32 процесса → 2 узла по 16.
# Запуск из корня репозитория после make:  scripts/polus/mpi.sh

for P in 1 4 8 16 32; do
PT=$(( P < 16 ? P : 16 ))
bsub <<JOB
#BSUB -J mpi_p$P
#BSUB -q short
#BSUB -n $P
#BSUB -R "span[ptile=$PT] affinity[core(1)]"
#BSUB -x
#BSUB -W 00:15
#BSUB -m "polus-c2-ib.bmc.hpc.cs.msu.ru polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -o mpi_p$P.%J.out
#BSUB -e mpi_p$P.%J.err
source /polusfs/setenv/setup.SMPI
for r in 1 2 3; do
    for N in 128 256 512; do
        mpiexec ./wave_mpi \$N 1
        mpiexec ./wave_mpi \$N pi
    done
done
JOB
done
