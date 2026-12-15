#!/bin/bash
# «Скворец» (Slurm): MPI, 1, 4, 8, 16, 32 процесса, сетки 128³–512³, L = 1 и L = π.
# Узел — 48 ядер, все конфигурации помещаются в один узел. Каждому процессу своё ядро.
# Запуск из корня репозитория после сборки:  scripts/skvorets/mpi.sh

for P in 1 4 8 16 32; do
sbatch <<JOB
#!/bin/bash
#SBATCH -J mpi_p$P
#SBATCH -p high
#SBATCH -N 1
#SBATCH -n $P
#SBATCH -t 00:15:00
#SBATCH -o mpi_p$P.%j.out
#SBATCH -e mpi_p$P.%j.err
source /etc/profile
for N in 128 256 512; do
    mpiexec -n $P -bind-to core ./wave_mpi \$N 1
    mpiexec -n $P -bind-to core ./wave_mpi \$N pi
done
JOB
done
