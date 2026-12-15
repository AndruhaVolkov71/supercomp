#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

int N;
double h, tau, at;
int nx, ny, nz;
int ox, oy, oz;
std::vector<double> X, Y, Z;

MPI_Comm cart;
int nb[3][2];
MPI_Datatype face[3];
long stride[3];

inline long id(int i, int j, int k) { return ((long)i * (ny + 2) + j) * (nz + 2) + k; }

void split(int n, int p, int c, int* start, int* count) {
    *count = n / p + (c < n % p ? 1 : 0);
    *start = c * (n / p) + std::min(c, n % p);
}

void exchange(double* u) {
    const int n[3] = {nx, ny, nz};
    for (int a = 0; a < 3; ++a) {
        MPI_Sendrecv(u + n[a] * stride[a], 1, face[a], nb[a][1], 0,
                     u,                    1, face[a], nb[a][0], 0, cart, MPI_STATUS_IGNORE);
        MPI_Sendrecv(u + stride[a],              1, face[a], nb[a][0], 1,
                     u + (n[a] + 1) * stride[a], 1, face[a], nb[a][1], 1, cart, MPI_STATUS_IGNORE);
    }
}

double step(const double* prev, const double* cur, double* next, double s, double t) {
    const double c = s * tau * tau / (h * h);
    const double ct = std::cos(at * t + 4 * M_PI);
    const long sx = stride[0], sy = stride[1];
    const int ib = (ox == 0) ? 2 : 1, ie = std::min(nx, N - ox);
    double err = 0;
#pragma omp parallel for collapse(2) reduction(max : err)
    for (int i = ib; i <= ie; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                const long q = id(i, j, k);
                next[q] = 2 * cur[q] - prev[q] +
                          c * (cur[q - sx] + cur[q + sx] + cur[q - sy] + cur[q + sy] +
                               cur[q - 1] + cur[q + 1] - 6 * cur[q]);
                const double d = std::fabs(next[q] - X[i] * Y[j] * Z[k] * ct);
                if (d > err) err = d;
            }
    return err;
}

int main(int argc, char** argv) {
    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    N = std::atoi(argv[1]);
    const double L = std::strcmp(argv[2], "pi") == 0 ? M_PI : std::atof(argv[2]);
    const double T = argc > 3 ? std::atof(argv[3]) : 0.01;
    const int K = argc > 4 ? std::atoi(argv[4]) : 20;
    h = L / N;
    tau = T / K;
    at = M_PI * std::sqrt(17.0) / L;

    int dims[3] = {0, 0, 0}, periods[3] = {0, 1, 1}, coords[3], rank;
    MPI_Dims_create(size, 3, dims);
    MPI_Cart_create(MPI_COMM_WORLD, 3, dims, periods, 1, &cart);
    MPI_Comm_rank(cart, &rank);
    MPI_Cart_coords(cart, rank, 3, coords);
    for (int a = 0; a < 3; ++a) MPI_Cart_shift(cart, a, 1, &nb[a][0], &nb[a][1]);

    split(N + 1, dims[0], coords[0], &ox, &nx);
    split(N,dims[1], coords[1], &oy, &ny);
    split(N,dims[2], coords[2], &oz, &nz);
    stride[0] = (long)(ny + 2) * (nz + 2);
    stride[1] = nz + 2;
    stride[2] = 1;

    MPI_Type_vector(1, (ny + 2) * (nz + 2), 1, MPI_DOUBLE, &face[0]);
    MPI_Type_vector(nx + 2, nz + 2, (ny + 2) * (nz + 2), MPI_DOUBLE, &face[1]);
    MPI_Type_vector((nx + 2) * (ny + 2), 1, nz + 2, MPI_DOUBLE, &face[2]);
    for (int a = 0; a < 3; ++a) MPI_Type_commit(&face[a]);

    const long size3 = (long)(nx + 2) * (ny + 2) * (nz + 2);
    double* prev = new double[size3];
    double* cur = new double[size3];
    double* next = new double[size3];
#pragma omp parallel for
    for (long q = 0; q < size3; ++q) prev[q] = cur[q] = next[q] = 0;

    MPI_Barrier(cart);
    const double t_start = MPI_Wtime();

    X.assign(nx + 2, 0.0);
    Y.assign(ny + 2, 0.0);
    Z.assign(nz + 2, 0.0);
    for (int i = 1; i <= nx; ++i) X[i] = std::sin(3 * M_PI * (ox + i - 1) * h / L);
    for (int j = 1; j <= ny; ++j) Y[j] = std::sin(2 * M_PI * (oy + j - 1) * h / L);
    for (int k = 1; k <= nz; ++k) Z[k] = std::sin(2 * M_PI * (oz + k - 1) * h / L);

    const double ct0 = std::cos(4 * M_PI);
    const int ib = (ox == 0) ? 2 : 1, ie = std::min(nx, N - ox);
#pragma omp parallel for collapse(2)
    for (int i = ib; i <= ie; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) prev[id(i, j, k)] = X[i] * Y[j] * Z[k] * ct0;
    exchange(prev);

    double err = step(prev, prev, cur, 0.5, tau);
    double err_max = err;

    for (int n = 2; n <= K; ++n) {
        exchange(cur);
        err = step(prev, cur, next, 1.0, n * tau);
        if (err > err_max) err_max = err;
        double* t = prev; prev = cur; cur = next; next = t;
    }

    double local[2] = {err_max, err}, global[2];
    MPI_Allreduce(local, global, 2, MPI_DOUBLE, MPI_MAX, cart);
    err_max = global[0];
    err = global[1];

    const double t_local = MPI_Wtime() - t_start;
    double time = 0;
    MPI_Reduce(&t_local, &time, 1, MPI_DOUBLE, MPI_MAX, 0, cart);
    if (rank == 0)
        std::printf("RESULT prog=hybrid N=%d L=%s T=%g K=%d np=%d threads=%d dims=%dx%dx%d time=%.6f err_max=%.6e err_final=%.6e\n",
                    N, argv[2], T, K, size, omp_get_max_threads(), dims[0], dims[1], dims[2], time, err_max, err);

    for (int a = 0; a < 3; ++a) MPI_Type_free(&face[a]);
    MPI_Comm_free(&cart);
    MPI_Finalize();
    return 0;
}
