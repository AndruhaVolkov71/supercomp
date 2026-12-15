#!/bin/bash
# MPI + OpenMP: 1, 2, 4, 8 процессов по 4 нити, сетки 128³–512³, L = 1 и L = π, по 3 повтора.
# У каждого процесса 4 своих ядра, не больше 4 процессов на узел: 8 процессов → 2 узла по 4.
# Запуск из корня репозитория после make:  scripts/polus/hybrid.sh

for P in 1 2 4 8; do
PT=$(( P < 4 ? P : 4 ))
bsub <<JOB
#BSUB -J hyb_p${P}_t4
#BSUB -q short
#BSUB -n $P
#BSUB -R "span[ptile=$PT] affinity[core(4)]"
#BSUB -x
#BSUB -W 00:15
#BSUB -m "polus-c2-ib.bmc.hpc.cs.msu.ru polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -o hyb_p${P}_t4.%J.out
#BSUB -e hyb_p${P}_t4.%J.err
source /polusfs/setenv/setup.SMPI
export OMP_NUM_THREADS=4
for r in 1 2 3; do
    for N in 128 256 512; do
        mpiexec ./wave_hybrid \$N 1
        mpiexec ./wave_hybrid \$N pi
    done
done
JOB
done
