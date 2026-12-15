#!/bin/bash
# «Скворец» (Slurm): MPI + OpenMP, 1, 2, 4, 8 процессов по 4 нити, сетки 128³–512³, L = 1 и L = π.
# Процессу 4 соседних ядра, нити привязаны к ядрам (OMP_PROC_BIND=close, OMP_PLACES=cores).
# Запуск из корня репозитория после сборки:  scripts/skvorets/hybrid.sh

for P in 1 2 4 8; do
sbatch <<JOB
#!/bin/bash
#SBATCH -J hyb_p${P}_t4
#SBATCH -p high
#SBATCH -N 1
#SBATCH -n $P
#SBATCH -c 4
#SBATCH -t 00:15:00
#SBATCH -o hyb_p${P}_t4.%j.out
#SBATCH -e hyb_p${P}_t4.%j.err
source /etc/profile
export OMP_NUM_THREADS=4 OMP_PROC_BIND=close OMP_PLACES=cores
for N in 128 256 512; do
    mpiexec -n $P -bind-to core:4 -map-by core:4 ./wave_hybrid \$N 1
    mpiexec -n $P -bind-to core:4 -map-by core:4 ./wave_hybrid \$N pi
done
JOB
done
