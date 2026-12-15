#!/bin/bash
# Последовательная программа, сетки 128³, 256³, 512³, L = 1 и L = π, по 3 повтора.
# Запуск из корня репозитория после make:  scripts/polus/seq.sh
# Результат: seq.<jobid>.out

bsub <<JOB
#BSUB -J seq
#BSUB -q short
#BSUB -n 1
#BSUB -x
#BSUB -W 00:15
#BSUB -m "polus-c2-ib.bmc.hpc.cs.msu.ru polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -o seq.%J.out
#BSUB -e seq.%J.err
for r in 1 2 3; do
    for N in 128 256 512; do
        ./wave_seq \$N 1
        ./wave_seq \$N pi
    done
done
JOB
