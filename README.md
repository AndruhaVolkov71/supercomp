# Трёхмерное волновое уравнение: OpenMP, MPI, MPI + OpenMP, MPI + CUDA

Задание по курсу «Суперкомпьютерное моделирование и технологии», вариант 4:
по x — однородные условия первого рода, по y и z — периодические.
Явная схема «крест», 7-точечный лапласиан, K = 20 шагов при T = 0.01.

## Программы

| Файл | Версия |
|---|---|
| `src/wave_seq.cpp` | последовательная |
| `src/wave_omp.cpp` | OpenMP |
| `src/wave_mpi.cpp` | MPI, трёхмерное блочное разбиение |
| `src/wave_hybrid.cpp` | MPI + OpenMP |
| `src/wave_mpi_cuda.cu` | MPI + CUDA |

Запуск любой программы: `wave_xxx N L [T] [K]`, где `N` — число отрезков по оси,
`L` — длина ребра куба (число или `pi`), по умолчанию `T = 0.01`, `K = 20`.
Программа печатает строку `RESULT ... time=<с> err_max=<погрешность>`.

## Сборка на IBM Polus

```bash
source /polusfs/setenv/setup.SMPI
make            # все версии
make mpi_cuda   # только MPI + CUDA (ARCH=sm_60, HOST_COMP=mpicc)
```

Сборка процессорных версий на своей машине (gcc + Open MPI):

```bash
make seq omp mpi hybrid CXX=g++ MPICXX=mpicxx OPT="-std=c++11 -O3" OMP=-fopenmp
```

## Запуски

Скрипты запускаются из корня репозитория после `make` и сами ставят задачи в очередь.

| Скрипт | Что запускает |
|---|---|
| `scripts/polus/seq.sh` | последовательная, сетки 128³–512³ |
| `scripts/polus/omp.sh` | OpenMP, 1–16 нитей |
| `scripts/polus/mpi.sh` | MPI, 1–32 процесса |
| `scripts/polus/hybrid.sh` | MPI + OpenMP, 1–8 процессов × 4 нити |
| `scripts/polus/big_cpu.sh` | все процессорные версии на сетке 870³, целый узел |
| `scripts/polus/mpi_cuda.sh` | MPI + CUDA на сетке 870³, 1 и 2 GPU |
| `scripts/skvorets/mpi.sh`, `hybrid.sh` | MPI и MPI + OpenMP на кластере «Скворец» (Slurm) |
