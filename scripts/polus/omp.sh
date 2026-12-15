#!/bin/bash
# OpenMP: 1, 2, 4, 8, 16 нитей, сетки 128³–512³, L = 1 и L = π, по 3 повтора.
# Процессу выделено 16 ядер (affinity[core(16)]) — каждой нити своё ядро.
# Запуск из корня репозитория после make:  scripts/polus/omp.sh

bsub <<JOB
#BSUB -J omp
#BSUB -q short
#BSUB -n 1
#BSUB -R "affinity[core(16)]"
#BSUB -x
#BSUB -W 00:15
#BSUB -m "polus-c2-ib.bmc.hpc.cs.msu.ru polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -o omp.%J.out
#BSUB -e omp.%J.err
for r in 1 2 3; do
    for t in 1 2 4 8 16; do
        for N in 128 256 512; do
            OMP_NUM_THREADS=\$t ./wave_omp \$N 1
            OMP_NUM_THREADS=\$t ./wave_omp \$N pi
        done
    done
done
JOB
