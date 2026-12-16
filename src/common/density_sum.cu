//
//  Copyright 2026 SALMON developers
//
//  Licensed under the Apache License, Version 2.0 (the "License");
//  you may not use this file except in compliance with the License.
//  You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
//  Unless required by applicable law or agreed to in writing, software
//  distributed under the License is distributed on an "AS IS" BASIS,
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
//  See the License for the specific language governing permissions and
//  limitations under the License.
//
// calc_density's orbital sum, rho(r) = sum_(io,ik) w(io,ik) |psi(r,io,ik)|^2, one thread a point.
#include "cuda_stencil.h"

namespace {

constexpr int NT = 96;           // threads per block
constexpr int U = 8;             // orbitals per thread in flight

struct Args {
    const double2* psi; const double* w; double* rho;
    int nx, ny, nio, nik;
    long long py, pz, po, pk;    // strides in points: row, plane, orbital, k
};

__global__ void __launch_bounds__(NT) point_sums(Args a)
{
    const int ix = blockIdx.x * NT + threadIdx.x, iy = blockIdx.y, iz = blockIdx.z;
    if (ix >= a.nx) return;
    const long long r = ix + iy * a.py + iz * a.pz;
    double s[U];
#pragma unroll
    for (int u = 0; u < U; ++u) s[u] = 0.0;
    for (int ik = 0; ik < a.nik; ++ik) {
        const double2* p = a.psi + r + ik * a.pk;
        const double* w = a.w + (long long)ik * a.nio;
        int io = 0;
        for (; io + U <= a.nio; io += U) {
            double2 t[U];
#pragma unroll
            for (int u = 0; u < U; ++u) t[u] = __ldg(p + (io + u) * a.po);
#pragma unroll
            for (int u = 0; u < U; ++u) s[u] = fma(w[io + u], fma(t[u].x, t[u].x, t[u].y * t[u].y), s[u]);
        }
        for (; io < a.nio; ++io) {
            const double2 t = __ldg(p + io * a.po);
            s[0] = fma(w[io], fma(t.x, t.x, t.y * t.y), s[0]);
        }
    }
    double sum = s[0];
#pragma unroll
    for (int u = 1; u < U; ++u) sum += s[u];
    a.rho[ix + (long long)a.nx * (iy + (long long)a.ny * iz)] = sum;
}

double* g_w = nullptr;
size_t g_cap = 0;

} // namespace

extern "C" {

// rho(nx,ny,nz) is contiguous; w(nio,nik) is host memory. Returns a cuda_stencil::Status.
int density_sum(const double* psi, const double* w, double* rho, int nx, int ny, int nz, int nio, int nik,
                long long py, long long pz, long long po, long long pk, unsigned long long stream)
{
    using namespace cuda_stencil;
    static int memory = -1;
    if (!device_ok()) return kDevice;
    if (memory < 0) memory = address_ok(psi) && address_ok(rho);
    if (!memory) return kMemory;
    const size_t n = (size_t)nio * nik;
    if (n > g_cap) {
        if (g_w) check(cudaFree(g_w), "density_sum", "cudaFree");
        check(cudaMalloc(&g_w, n * sizeof(double)), "density_sum", "cudaMalloc");
        g_cap = n;
    }
    cudaStream_t st = (cudaStream_t)stream;
    if (n > 0) check(cudaMemcpyAsync(g_w, w, n * sizeof(double), cudaMemcpyHostToDevice, st),
                     "density_sum", "cudaMemcpyAsync");
    Args a{(const double2*)psi, g_w, rho, nx, ny, nio, nik, py, pz, po, pk};
    point_sums<<<dim3((nx + NT - 1) / NT, ny, nz), NT, 0, st>>>(a);
    check(cudaGetLastError(), "density_sum", "point_sums");
    check(cudaStreamSynchronize(st), "density_sum", "cudaStreamSynchronize");
    return kOk;
}

} // extern "C"
