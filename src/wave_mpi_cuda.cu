#include <mpi.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

int N;
double h, tau, at;
int nx, ny, nz;
int ox, oy, oz;
int rank;

MPI_Comm cart;
int nb[3][2];
long stride[3];
int fn1[3], fn2[3];
long fs1[3], fs2[3];

double* dbuf;
double *hsend, *hrecv;

double t_init, t_u0, t_step, t_pack, t_d2h, t_h2d, t_sendrecv, t_allreduce, t_final;

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

void split(int n, int p, int c, int* start, int* count) {
    *count = n / p + (c < n % p ? 1 : 0);
    *start = c * (n / p) + std::min(c, n % p);
}

__global__ void pack(const double* u, double* buf, int n1, int n2, long s1, long s2) {
    const long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t < (long)n1 * n2) buf[t] = u[(t / n2) * s1 + (t % n2) * s2];
}

__global__ void unpack(double* u, const double* buf, int n1, int n2, long s1, long s2) {
    const long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t < (long)n1 * n2) u[(t / n2) * s1 + (t % n2) * s2] = buf[t];
}

__global__ void init(double* u, const double* X, const double* Y, const double* Z,
                     int ib, int ny, int nz, double ct) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
    const int i = blockIdx.z + ib;
    if (j <= ny && k <= nz) u[((long)i * (ny + 2) + j) * (nz + 2) + k] = X[i] * Y[j] * Z[k] * ct;
}

__device__ double block_max(double e) {
    __shared__ double s[256];
    const int nt = blockDim.x * blockDim.y;
    const int tid = threadIdx.y * blockDim.x + threadIdx.x;
    s[tid] = e;
    __syncthreads();
    for (int half = nt / 2; half; half >>= 1) {
        if (tid < half) s[tid] = fmax(s[tid], s[tid + half]);
        __syncthreads();
    }
    return s[0];
}

__global__ void step(const double* prev, const double* cur, double* next,
                     const double* X, const double* Y, const double* Z,
                     int ib, int ie, int ny, int nz, double c, double ct, double* err) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
    const long sx = (long)(ny + 2) * (nz + 2), sy = nz + 2;
    double e = 0;
    if (j <= ny && k <= nz)
        for (int i = ib; i <= ie; ++i) {
            const long q = i * sx + j * sy + k;
            next[q] = 2 * cur[q] - prev[q] +
                      c * (cur[q - sx] + cur[q + sx] + cur[q - sy] + cur[q + sy] +
                           cur[q - 1] + cur[q + 1] - 6 * cur[q]);
            e = fmax(e, fabs(next[q] - X[i] * Y[j] * Z[k] * ct));
        }

    const unsigned bid = blockIdx.y * gridDim.x + blockIdx.x;
    const unsigned tid = threadIdx.y * blockDim.x + threadIdx.x;
    e = block_max(e);
    if (tid == 0) err[bid] = e;
}

void exchange(double* u) {
    const int n[3] = {nx, ny, nz};
    for (int a = 0; a < 3; ++a) {
        const long cnt = (long)fn1[a] * fn2[a];
        const int blocks = (cnt + 255) / 256;
        const int from[2] = {n[a], 1}, to[2] = {0, n[a] + 1};
        const int dst[2] = {nb[a][1], nb[a][0]}, src[2] = {nb[a][0], nb[a][1]};
        for (int d = 0; d < 2; ++d) {
            double t0 = now();
            pack<<<blocks, 256>>>(u + from[d] * stride[a], dbuf, fn1[a], fn2[a], fs1[a], fs2[a]);
            cudaDeviceSynchronize();
            t_pack += now() - t0;
            if (dst[d] == rank) {
                t0 = now();
                unpack<<<blocks, 256>>>(u + to[d] * stride[a], dbuf, fn1[a], fn2[a], fs1[a], fs2[a]);
                cudaDeviceSynchronize();
                t_pack += now() - t0;
                continue;
            }
            t0 = now();
            cudaMemcpy(hsend, dbuf, cnt * sizeof(double), cudaMemcpyDeviceToHost);
            t_d2h += now() - t0;
            t0 = now();
            MPI_Sendrecv(hsend, cnt, MPI_DOUBLE, dst[d], d, hrecv, cnt, MPI_DOUBLE, src[d], d,
                         cart, MPI_STATUS_IGNORE);
            t_sendrecv += now() - t0;
            if (src[d] == MPI_PROC_NULL) continue;
            t0 = now();
            cudaMemcpy(dbuf, hrecv, cnt * sizeof(double), cudaMemcpyHostToDevice);
            t_h2d += now() - t0;
            t0 = now();
            unpack<<<blocks, 256>>>(u + to[d] * stride[a], dbuf, fn1[a], fn2[a], fs1[a], fs2[a]);
            cudaDeviceSynchronize();
            t_pack += now() - t0;
        }
    }
}

int main(int argc, char** argv) {
    const double t_prog = now();
    MPI_Init(&argc, &argv);
    int size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    N = std::atoi(argv[1]);
    const double L = std::strcmp(argv[2], "pi") == 0 ? M_PI : std::atof(argv[2]);
    const double T = argc > 3 ? std::atof(argv[3]) : 0.01;
    const int K = argc > 4 ? std::atoi(argv[4]) : 20;
    h = L / N;
    tau = T / K;
    at = M_PI * std::sqrt(17.0) / L;

    MPI_Comm node;
    int local, ngpu;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
    MPI_Comm_rank(node, &local);
    MPI_Comm_free(&node);
    cudaGetDeviceCount(&ngpu);
    cudaSetDevice(local % ngpu);

    int dims[3] = {0, 0, 0}, periods[3] = {0, 1, 1}, coords[3];
    MPI_Dims_create(size, 3, dims);
    MPI_Cart_create(MPI_COMM_WORLD, 3, dims, periods, 1, &cart);
    MPI_Comm_rank(cart, &rank);
    MPI_Cart_coords(cart, rank, 3, coords);
    for (int a = 0; a < 3; ++a) MPI_Cart_shift(cart, a, 1, &nb[a][0], &nb[a][1]);

    split(N + 1, dims[0], coords[0], &ox, &nx);
    split(N, dims[1], coords[1], &oy, &ny);
    split(N, dims[2], coords[2], &oz, &nz);
    stride[0] = (long)(ny + 2) * (nz + 2);
    stride[1] = nz + 2;
    stride[2] = 1;
    fn1[0] = ny + 2; fs1[0] = stride[1]; fn2[0] = nz + 2; fs2[0] = 1;
    fn1[1] = nx + 2; fs1[1] = stride[0]; fn2[1] = nz + 2; fs2[1] = 1;
    fn1[2] = nx + 2; fs1[2] = stride[0]; fn2[2] = ny + 2; fs2[2] = stride[1];
    const long maxface = std::max((long)fn1[0] * fn2[0], std::max((long)fn1[1] * fn2[1], (long)fn1[2] * fn2[2]));
    cudaMalloc(&dbuf, maxface * sizeof(double));
    cudaMallocHost(&hsend, maxface * sizeof(double));
    cudaMallocHost(&hrecv, maxface * sizeof(double));

    const dim3 block(32, 8);
    const dim3 grid((nz + 31) / 32, (ny + 7) / 8);
    const int nblocks = grid.x * grid.y;

    const long size3 = (long)(nx + 2) * (ny + 2) * (nz + 2);
    const long errsize = (long)(K + 1) * nblocks;
    double *prev, *cur, *next, *dX, *dY, *dZ;
    double* derr;
    cudaMalloc(&prev, size3 * sizeof(double));
    cudaMalloc(&cur, size3 * sizeof(double));
    cudaMalloc(&next, size3 * sizeof(double));
    cudaMalloc(&dX, (nx + 2) * sizeof(double));
    cudaMalloc(&dY, (ny + 2) * sizeof(double));
    cudaMalloc(&dZ, (nz + 2) * sizeof(double));
    cudaMalloc(&derr, errsize * sizeof(double));
    cudaMemset(prev, 0, size3 * sizeof(double));
    cudaMemset(cur, 0, size3 * sizeof(double));
    cudaMemset(next, 0, size3 * sizeof(double));
    cudaMemset(derr, 0, errsize * sizeof(double));
    cudaDeviceSynchronize();

    MPI_Barrier(cart);
    const double t_start = MPI_Wtime();
    t_init = now() - t_prog;

    double t0 = now();
    std::vector<double> X(nx + 2, 0.0), Y(ny + 2, 0.0), Z(nz + 2, 0.0);
    for (int i = 1; i <= nx; ++i) X[i] = std::sin(3 * M_PI * (ox + i - 1) * h / L);
    for (int j = 1; j <= ny; ++j) Y[j] = std::sin(2 * M_PI * (oy + j - 1) * h / L);
    for (int k = 1; k <= nz; ++k) Z[k] = std::sin(2 * M_PI * (oz + k - 1) * h / L);
    t_u0 += now() - t0;
    t0 = now();
    cudaMemcpy(dX, X.data(), (nx + 2) * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(dY, Y.data(), (ny + 2) * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(dZ, Z.data(), (nz + 2) * sizeof(double), cudaMemcpyHostToDevice);
    t_h2d += now() - t0;

    const int ib = (ox == 0) ? 2 : 1, ie = std::min(nx, N - ox);
    const double c = tau * tau / (h * h);

    t0 = now();
    if (ie >= ib) init<<<dim3(grid.x, grid.y, ie - ib + 1), block>>>(prev, dX, dY, dZ, ib, ny, nz, std::cos(4 * M_PI));
    cudaDeviceSynchronize();
    t_u0 += now() - t0;
    exchange(prev);

    t0 = now();
    step<<<grid, block>>>(prev, prev, cur, dX, dY, dZ, ib, ie, ny, nz, 0.5 * c,
                          std::cos(at * tau + 4 * M_PI), derr + nblocks);
    cudaDeviceSynchronize();
    t_step += now() - t0;

    for (int n = 2; n <= K; ++n) {
        exchange(cur);
        t0 = now();
        step<<<grid, block>>>(prev, cur, next, dX, dY, dZ, ib, ie, ny, nz, c,
                              std::cos(at * n * tau + 4 * M_PI), derr + (long)n * nblocks);
        cudaDeviceSynchronize();
        t_step += now() - t0;
        double* t = prev; prev = cur; cur = next; next = t;
    }

    t0 = now();
    std::vector<double> e(errsize);
    cudaMemcpy(e.data(), derr, errsize * sizeof(double), cudaMemcpyDeviceToHost);
    t_d2h += now() - t0;

    double local_err[2] = {*std::max_element(e.begin(), e.end()),
                           *std::max_element(e.end() - nblocks, e.end())}, global[2];
    t0 = now();
    MPI_Allreduce(local_err, global, 2, MPI_DOUBLE, MPI_MAX, cart);
    t_allreduce += now() - t0;

    const double t_local = MPI_Wtime() - t_start;
    const double t_fin = now();
    double time = 0;
    MPI_Reduce(&t_local, &time, 1, MPI_DOUBLE, MPI_MAX, 0, cart);
    if (rank == 0)
        std::printf("RESULT prog=mpi_cuda N=%d L=%s T=%g K=%d np=%d dims=%dx%dx%d time=%.6f err_max=%.6e err_final=%.6e\n",
                    N, argv[2], T, K, size, dims[0], dims[1], dims[2], time, global[0], global[1]);

    double tl[8] = {t_init, t_u0, t_step, t_pack, t_d2h, t_h2d, t_sendrecv, t_allreduce}, tm[8];
    MPI_Reduce(tl, tm, 8, MPI_DOUBLE, MPI_MAX, 0, cart);

    cudaFree(prev); cudaFree(cur); cudaFree(next);
    cudaFree(dX); cudaFree(dY); cudaFree(dZ); cudaFree(derr); cudaFree(dbuf);
    cudaFreeHost(hsend); cudaFreeHost(hrecv);
    MPI_Comm_free(&cart);
    MPI_Finalize();
    t_final = now() - t_fin;
    if (rank == 0)
        std::printf("TIMES prog=mpi_cuda N=%d np=%d init=%.6f u0=%.6f step=%.6f pack=%.6f d2h=%.6f h2d=%.6f "
                    "sendrecv=%.6f allreduce=%.6f final=%.6f total=%.6f\n",
                    N, size, tm[0], tm[1], tm[2], tm[3], tm[4], tm[5], tm[6], tm[7], t_final,
                    now() - t_prog);
    return 0;
}
