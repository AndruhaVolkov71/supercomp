#include <omp.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

int N;
double h, tau, at;
std::vector<double> X, Y;

inline long id(int i, int j, int k) { return ((long)i * (N + 2) + j) * (N + 2) + k; }

void fill_ghosts(double* u) {
#pragma omp parallel for collapse(2)
    for (int i = 1; i < N; ++i)
        for (int m = 1; m <= N; ++m) {
            u[id(i, 0, m)]     = u[id(i, N, m)];
            u[id(i, N + 1, m)] = u[id(i, 1, m)];
            u[id(i, m, 0)]     = u[id(i, m, N)];
            u[id(i, m, N + 1)] = u[id(i, m, 1)];
        }
}

double step(const double* prev, const double* cur, double* next, double s, double t) {
    const double c = s * tau * tau / (h * h);
    const double ct = std::cos(at * t + 4 * M_PI);
    const long sx = (long)(N + 2) * (N + 2), sy = N + 2;
    double err = 0;
#pragma omp parallel for collapse(2) reduction(max : err)
    for (int i = 1; i < N; ++i)
        for (int j = 1; j <= N; ++j)
            for (int k = 1; k <= N; ++k) {
                const long q = id(i, j, k);
                next[q] = 2 * cur[q] - prev[q] +
                          c * (cur[q - sx] + cur[q + sx] + cur[q - sy] + cur[q + sy] +
                               cur[q - 1] + cur[q + 1] - 6 * cur[q]);
                const double d = std::fabs(next[q] - X[i] * Y[j] * Y[k] * ct);
                if (d > err) err = d;
            }
    return err;
}

int main(int argc, char** argv) {
    N = std::atoi(argv[1]);
    const double L = std::strcmp(argv[2], "pi") == 0 ? M_PI : std::atof(argv[2]);
    const double T = argc > 3 ? std::atof(argv[3]) : 0.01;
    const int K = argc > 4 ? std::atoi(argv[4]) : 20;
    h = L / N;
    tau = T / K;
    at = M_PI * std::sqrt(17.0) / L;

    const long size = (long)(N + 1) * (N + 2) * (N + 2);
    double* prev = new double[size];
    double* cur = new double[size];
    double* next = new double[size];
#pragma omp parallel for
    for (long q = 0; q < size; ++q) prev[q] = cur[q] = next[q] = 0;

    const double t_start = omp_get_wtime();

    X.assign(N + 1, 0.0);
    Y.assign(N + 2, 0.0);
    for (int i = 0; i <= N; ++i) X[i] = std::sin(3 * M_PI * i * h / L);
    for (int j = 1; j <= N; ++j) Y[j] = std::sin(2 * M_PI * (j - 1) * h / L);

    const double ct0 = std::cos(4 * M_PI);
#pragma omp parallel for collapse(2)
    for (int i = 1; i < N; ++i)
        for (int j = 1; j <= N; ++j)
            for (int k = 1; k <= N; ++k) prev[id(i, j, k)] = X[i] * Y[j] * Y[k] * ct0;
    fill_ghosts(prev);

    double err = step(prev, prev, cur, 0.5, tau);
    double err_max = err;

    for (int n = 2; n <= K; ++n) {
        fill_ghosts(cur);
        err = step(prev, cur, next, 1.0, n * tau);
        if (err > err_max) err_max = err;
        double* t = prev; prev = cur; cur = next; next = t;
    }

    const double time = omp_get_wtime() - t_start;
    std::printf("RESULT prog=omp N=%d L=%s T=%g K=%d threads=%d time=%.6f err_max=%.6e err_final=%.6e\n",
                N, argv[2], T, K, omp_get_max_threads(), time, err_max, err);
    return 0;
}
