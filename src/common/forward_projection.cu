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
// uvpsi(ilma,io) = rinv(ilma) sum_j conj(zekr_uV(j,ilma)) psi(jxyz(j,ia),io). A block owns one atom and
// NB orbitals, streams the points by cp.async, and splits each projector x orbital tile over S lanes.
#include "cuda_stencil.h"
#include <cuda_pipeline.h>
#include <algorithm>
#include <vector>

namespace {

struct ProjArgs {
    const int* __restrict__ mps; const int* __restrict__ nproj; const int* __restrict__ l2g;
    const long long* __restrict__ goff; const double* __restrict__ rinv;
    const double2* __restrict__ zekr; const double2* __restrict__ psi; double2* __restrict__ out;
    int maxp, npsmax, nio;
    long long z2, s5, ub3;
};

struct CurrentArgs {
    ProjArgs p;                       // p.out unused
    const double* __restrict__ rxyz;  // [natom][npsmax][3]
    const double* __restrict__ w;     // [nio] occupation times k weight
    double* __restrict__ part;        // [natom][ceil(nio/NB)][3]
};

template <int NB, int J, int TP, int TO, int S, int MAXP>
__global__ void __launch_bounds__(((NB / TO) * ((MAXP + TP - 1) / TP) * S + 31) / 32 * 32) forward_projection_kernel(ProjArgs a)
{
    extern __shared__ double2 smem[];
    double2* U = smem;                  // [2][NB][J]
    double2* Z = U + 2 * NB * J;        // [2][MAXP][J]

    constexpr int TGO = NB / TO, TGP = (MAXP + TP - 1) / TP, NT = (TGO * TGP * S + 31) / 32 * 32;
    static_assert(S >= 1 && S <= 32 && !(S & (S - 1)), "point split within a warp");
    const int ia = blockIdx.y, t = threadIdx.x;
    const int io0 = blockIdx.x * NB, no = min(NB, a.nio - io0);
    const int mps = a.mps[ia], np = a.nproj[ia];
    const int* l2g = a.l2g + (long long)ia * a.maxp;
    const long long* goff = a.goff + (long long)ia * a.npsmax;

    auto stage = [&](int j0, int buf) {
        const int nj = min(J, mps - j0);
        for (int e = t; e < NB * J; e += NT) {
            const int o = e / J, j = e % J;
            if (o < no && j < nj)
                __pipeline_memcpy_async(U + buf * NB * J + e, a.psi + goff[j0 + j] + (long long)(io0 + o) * a.s5, 16);
        }
        for (int e = t; e < MAXP * J; e += NT) {
            const int p = e / J, j = e % J;
            if (p < np && j < nj)
                __pipeline_memcpy_async(Z + buf * MAXP * J + e, a.zekr + (long long)l2g[p] * a.z2 + j0 + j, 16);
        }
        __pipeline_commit();
    };

    const int sj = t % S, tile = t / S;            // this thread takes points sj, sj+S, ...
    const int to = (tile % TGO) * TO, tp = (tile / TGO) * TP;
    const bool live = tile < TGO * TGP && tp < np && to < no;

    double2 acc[TP][TO];
#pragma unroll
    for (int p = 0; p < TP; ++p)
#pragma unroll
        for (int o = 0; o < TO; ++o) acc[p][o] = make_double2(0.0, 0.0);

    if (mps > 0) stage(0, 0);
    int buf = 0;
    for (int j0 = 0; j0 < mps; j0 += J, buf ^= 1) {
        __pipeline_wait_prior(0);
        __syncthreads();                // this chunk has landed and the last one's buffer is free
        if (j0 + J < mps) stage(j0 + J, buf ^ 1);
        if (!live) continue;
        const int nj = min(J, mps - j0);
        const double2* Ub = U + buf * NB * J + to * J;
        const double2* Zb = Z + buf * MAXP * J + tp * J;
        for (int j = sj; j < nj; j += S) {
            double2 z[TP], u[TO];
#pragma unroll
            for (int p = 0; p < TP; ++p) z[p] = tp + p < np ? Zb[p * J + j] : make_double2(0.0, 0.0);
#pragma unroll
            for (int o = 0; o < TO; ++o) u[o] = to + o < no ? Ub[o * J + j] : make_double2(0.0, 0.0);
#pragma unroll
            for (int p = 0; p < TP; ++p)
#pragma unroll
                for (int o = 0; o < TO; ++o) {
                    acc[p][o].x = fma(z[p].x, u[o].x, fma(z[p].y, u[o].y, acc[p][o].x));
                    acc[p][o].y = fma(z[p].x, u[o].y, fma(-z[p].y, u[o].x, acc[p][o].y));
                }
        }
    }
    for (int d = S / 2; d > 0; d >>= 1)
#pragma unroll
        for (int p = 0; p < TP; ++p)
#pragma unroll
            for (int o = 0; o < TO; ++o) {
                acc[p][o].x += __shfl_xor_sync(0xffffffffu, acc[p][o].x, d);
                acc[p][o].y += __shfl_xor_sync(0xffffffffu, acc[p][o].y, d);
            }
    if (!live || sj) return;
#pragma unroll
    for (int p = 0; p < TP; ++p)
#pragma unroll
        for (int o = 0; o < TO; ++o)
            if (tp + p < np && to + o < no) {
                const int il = l2g[tp + p];
                const double r = a.rinv[il];
                a.out[(long long)(io0 + to + o) * a.ub3 + il] = make_double2(acc[p][o].x * r, acc[p][o].y * r);
            }
}

constexpr int NB = 16, J = 32, TP = 3, TO = 2, S = 4;  // orbitals, points a chunk, tile, lanes

// The current, j_d = 2 sum w(io) rinv(ilma) Im(conj(<uV|r_d psi>) <uV|psi>): the same streaming with
// four weighted sums a register tile, reduced to three numbers a block.
template <int NB, int J, int TP, int TO, int S, int MAXP>
__global__ void __launch_bounds__(((NB / TO) * ((MAXP + TP - 1) / TP) * S + 31) / 32 * 32)
current_projection_kernel(CurrentArgs a)
{
    constexpr int TGO = NB / TO, TGP = (MAXP + TP - 1) / TP, NT = (TGO * TGP * S + 31) / 32 * 32;
    extern __shared__ double2 smem[];
    double2* U = smem;                                                    // [2][NB][J]
    double2* Z = U + 2 * NB * J;                                          // [2][MAXP][J]
    double* R = reinterpret_cast<double*>(Z + 2 * MAXP * J);              // [2][J][3]
    double* W = R + 2 * J * 3;                                            // [NT / 32][3]

    const int ia = blockIdx.y, t = threadIdx.x;
    const int io0 = blockIdx.x * NB, no = min(NB, a.p.nio - io0);
    const int mps = a.p.mps[ia], np = a.p.nproj[ia];
    const int* l2g = a.p.l2g + (long long)ia * a.p.maxp;
    const long long* goff = a.p.goff + (long long)ia * a.p.npsmax;
    const double* rxyz = a.rxyz + (long long)ia * a.p.npsmax * 3;

    auto stage = [&](int j0, int buf) {
        const int nj = min(J, mps - j0);
        for (int e = t; e < NB * J; e += NT) {
            const int o = e / J, j = e % J;
            if (o < no && j < nj)
                __pipeline_memcpy_async(U + buf * NB * J + e, a.p.psi + goff[j0 + j] + (long long)(io0 + o) * a.p.s5, 16);
        }
        for (int e = t; e < MAXP * J; e += NT) {
            const int p = e / J, j = e % J;
            if (p < np && j < nj)
                __pipeline_memcpy_async(Z + buf * MAXP * J + e, a.p.zekr + (long long)l2g[p] * a.p.z2 + j0 + j, 16);
        }
        for (int e = t; e < J * 3; e += NT)
            if (e < nj * 3) __pipeline_memcpy_async(R + buf * J * 3 + e, rxyz + j0 * 3 + e, 8);
        __pipeline_commit();
    };

    const int sj = t % S, tile = t / S;
    const int to = (tile % TGO) * TO, tp = (tile / TGO) * TP;
    const bool live = tile < TGO * TGP && tp < np && to < no;

    double2 acc[4][TP][TO];              // <uV|psi>, <uV|x psi>, <uV|y psi>, <uV|z psi>
#pragma unroll
    for (int c = 0; c < 4; ++c)
#pragma unroll
        for (int p = 0; p < TP; ++p)
#pragma unroll
            for (int o = 0; o < TO; ++o) acc[c][p][o] = make_double2(0.0, 0.0);

    if (mps > 0) stage(0, 0);
    int buf = 0;
    for (int j0 = 0; j0 < mps; j0 += J, buf ^= 1) {
        __pipeline_wait_prior(0);
        __syncthreads();
        if (j0 + J < mps) stage(j0 + J, buf ^ 1);
        if (!live) continue;
        const int nj = min(J, mps - j0);
        const double2* Ub = U + buf * NB * J + to * J;
        const double2* Zb = Z + buf * MAXP * J + tp * J;
        const double* Rb = R + buf * J * 3;
        for (int j = sj; j < nj; j += S) {
            double2 z[TP], u[TO];
            const double x = Rb[3 * j], y = Rb[3 * j + 1], zz = Rb[3 * j + 2];
#pragma unroll
            for (int p = 0; p < TP; ++p) z[p] = tp + p < np ? Zb[p * J + j] : make_double2(0.0, 0.0);
#pragma unroll
            for (int o = 0; o < TO; ++o) u[o] = to + o < no ? Ub[o * J + j] : make_double2(0.0, 0.0);
#pragma unroll
            for (int p = 0; p < TP; ++p)
#pragma unroll
                for (int o = 0; o < TO; ++o) {
                    const double re = fma(z[p].x, u[o].x, z[p].y * u[o].y);   // conj(z) u
                    const double im = fma(z[p].x, u[o].y, -z[p].y * u[o].x);
                    acc[0][p][o].x += re;
                    acc[0][p][o].y += im;
                    acc[1][p][o].x = fma(x, re, acc[1][p][o].x);
                    acc[1][p][o].y = fma(x, im, acc[1][p][o].y);
                    acc[2][p][o].x = fma(y, re, acc[2][p][o].x);
                    acc[2][p][o].y = fma(y, im, acc[2][p][o].y);
                    acc[3][p][o].x = fma(zz, re, acc[3][p][o].x);
                    acc[3][p][o].y = fma(zz, im, acc[3][p][o].y);
                }
        }
    }

    for (int d = S / 2; d > 0; d >>= 1)
#pragma unroll
        for (int c = 0; c < 4; ++c)
#pragma unroll
            for (int p = 0; p < TP; ++p)
#pragma unroll
                for (int o = 0; o < TO; ++o) {
                    acc[c][p][o].x += __shfl_xor_sync(0xffffffffu, acc[c][p][o].x, d);
                    acc[c][p][o].y += __shfl_xor_sync(0xffffffffu, acc[c][p][o].y, d);
                }

    double jw[3] = {0.0, 0.0, 0.0};
    if (live && !sj) {
#pragma unroll
        for (int p = 0; p < TP; ++p)
#pragma unroll
            for (int o = 0; o < TO; ++o)
                if (tp + p < np && to + o < no) {
                    const double f = 2.0 * a.p.rinv[l2g[tp + p]] * a.w[io0 + to + o];
                    const double2 s0 = acc[0][p][o];
#pragma unroll
                    for (int d = 0; d < 3; ++d) jw[d] += f * (acc[d + 1][p][o].x * s0.y - acc[d + 1][p][o].y * s0.x);
                }
    }
#pragma unroll
    for (int d = 16; d > 0; d >>= 1)
#pragma unroll
        for (int c = 0; c < 3; ++c) jw[c] += __shfl_xor_sync(0xffffffffu, jw[c], d);
    if (!(t % 32))
#pragma unroll
        for (int c = 0; c < 3; ++c) W[t / 32 * 3 + c] = jw[c];
    __syncthreads();
    if (t == 0) {
        double* out = a.part + 3 * ((long long)ia * gridDim.x + blockIdx.x);
#pragma unroll
        for (int c = 0; c < 3; ++c) {
            double s = 0.0;
            for (int k = 0; k < NT / 32; ++k) s += W[k * 3 + c];
            out[c] = s;
        }
    }
}

// Built from ppg's tables; the caller rebuilds it when they or the grid strides change.
struct Plan {
    int natom = 0, maxp = 0, npsmax = 0;
    int* mps = nullptr; int* nproj = nullptr; int* l2g = nullptr;
    long long* goff = nullptr; double* rinv = nullptr;
    int nio = 0; double* w = nullptr; double* part = nullptr;  // current only
};
Plan g_plan;

struct Variant {
    int maxp;
    size_t smem;
    void (*set)(int);
    void (*run)(const ProjArgs&, int, cudaStream_t);
    size_t cur_smem;
    void (*run_cur)(const CurrentArgs&, int, cudaStream_t);
};

template <int MAXP>
constexpr int threads() { return ((NB / TO) * ((MAXP + TP - 1) / TP) * S + 31) / 32 * 32; }

template <int MAXP>
constexpr size_t current_smem()
{
    return sizeof(double2) * 2 * J * (NB + MAXP) + sizeof(double) * (2 * J * 3 + threads<MAXP>() / 32 * 3);
}

template <int MAXP>
void set_smem(int bytes)
{
    auto k = forward_projection_kernel<NB, J, TP, TO, S, MAXP>;
    cuda_stencil::check(cudaFuncSetAttribute(k, cudaFuncAttributeMaxDynamicSharedMemorySize, bytes),
                        "forward_projection", "cudaFuncSetAttribute");
    auto c = current_projection_kernel<NB, J, TP, TO, S, MAXP>;
    cuda_stencil::check(cudaFuncSetAttribute(c, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)current_smem<MAXP>()),
                        "current_projection", "cudaFuncSetAttribute");
}

template <int MAXP>
void run(const ProjArgs& a, int natom, cudaStream_t s)
{
    const size_t smem = sizeof(double2) * 2 * J * (NB + MAXP);
    auto k = forward_projection_kernel<NB, J, TP, TO, S, MAXP>;
    k<<<dim3((a.nio + NB - 1) / NB, natom), threads<MAXP>(), smem, s>>>(a);
}

template <int MAXP>
void run_current(const CurrentArgs& a, int natom, cudaStream_t s)
{
    auto k = current_projection_kernel<NB, J, TP, TO, S, MAXP>;
    k<<<dim3((a.p.nio + NB - 1) / NB, natom), threads<MAXP>(), current_smem<MAXP>(), s>>>(a);
}

#define VARIANT(M) {M, sizeof(double2) * 2 * J * (NB + M), set_smem<M>, run<M>, current_smem<M>(), run_current<M>}
const Variant kVariants[] = {VARIANT(8), VARIANT(18), VARIANT(32)};  // by projectors an atom
const Variant* g_variant = nullptr;

void release(Plan& p)
{
    cudaFree(p.mps); cudaFree(p.nproj); cudaFree(p.l2g); cudaFree(p.goff); cudaFree(p.rinv); cudaFree(p.w); cudaFree(p.part);
    p = Plan();
}

template <class T>
bool upload(T*& d, const std::vector<T>& h)
{
    if (h.empty()) return true;
    if (cudaMalloc(&d, sizeof(T) * h.size()) != cudaSuccess) {
        cudaGetLastError();
        return false;
    }
    cuda_stencil::check(cudaMemcpy(d, h.data(), sizeof(T) * h.size(), cudaMemcpyHostToDevice),
                        "forward_projection", "cudaMemcpy");
    return true;
}

} // namespace

extern "C" {

// Fortran layouts: mps(natom), jxyz(3,npsmax,natom), ia_tbl(nlma) 1-based, rinv(nlma).
// lb and s2, s3 are the lower bounds and strides of psi's grid. Returns a cuda_stencil::Status.
int forward_projection_plan(int natom, int npsmax, int nlma, const int* mps, const int* jxyz, const int* ia_tbl,
                            const double* rinv, int lb1, int lb2, int lb3, long long s2, long long s3)
{
    using namespace cuda_stencil;
    release(g_plan);
    g_variant = nullptr;
    if (!device_ok()) return kDevice;
    std::vector<int> n(natom, 0);
    for (int il = 0; il < nlma; ++il) ++n[ia_tbl[il] - 1];
    int maxp = 0;
    for (int ia = 0; ia < natom; ++ia) maxp = std::max(maxp, n[ia]);
    for (const Variant& v : kVariants)
        if (maxp <= v.maxp) { g_variant = &v; break; }
    if (!g_variant) return kShape;
    if (g_variant->cur_smem > (size_t)device_attr(cudaDevAttrMaxSharedMemoryPerBlockOptin)) return kNoFit;

    std::vector<int> l2g((size_t)natom * maxp, 0), cursor(natom, 0);
    for (int il = 0; il < nlma; ++il) {
        const int ia = ia_tbl[il] - 1;
        l2g[(size_t)ia * maxp + cursor[ia]++] = il;
    }
    std::vector<long long> goff((size_t)natom * npsmax, 0);
    for (int ia = 0; ia < natom; ++ia)
        for (int j = 0; j < mps[ia]; ++j) {
            const int* c = jxyz + 3 * ((size_t)ia * npsmax + j);
            goff[(size_t)ia * npsmax + j] = (c[0] - lb1) + (long long)(c[1] - lb2) * s2 + (long long)(c[2] - lb3) * s3;
        }

    Plan& p = g_plan;
    p.natom = natom;
    p.maxp = maxp;
    p.npsmax = npsmax;
    if (!(upload(p.mps, std::vector<int>(mps, mps + natom)) && upload(p.nproj, n) && upload(p.l2g, l2g)
          && upload(p.goff, goff) && upload(p.rinv, std::vector<double>(rinv, rinv + nlma)))) {
        release(p);
        return kMemory;
    }
    g_variant->set((int)g_variant->smem);
    return kOk;
}

// Writes uvpsi for every spin, k-point and band group, and waits for it. zoff0 and poff0 are the
// 0-based offsets of the first k-point (and band group) in zekr_uV and psi.
int forward_projection(const void* zekr, const void* psi, void* out, int nspin, int nio, int nik, int nim,
                       long long z2, long long z3, long long s4, long long s5, long long s6, long long s7,
                       long long ub2, long long ub3, long long ub4, long long ub5,
                       long long zoff0, long long poff0, unsigned long long stream)
{
    using namespace cuda_stencil;
    static int memory = -1;
    if (memory < 0) memory = address_ok(zekr) && address_ok(psi) && address_ok(out);
    if (!memory) return kMemory;
    const Plan& p = g_plan;
    if (p.natom == 0 || nio == 0) return kOk;
    cudaStream_t s = (cudaStream_t)stream;
    for (int im = 0; im < nim; ++im)
        for (int ik = 0; ik < nik; ++ik)
            for (int is = 0; is < nspin; ++is) {
                ProjArgs a{p.mps, p.nproj, p.l2g, p.goff, p.rinv,
                           (const double2*)zekr + zoff0 + ik * z3,
                           (const double2*)psi + poff0 + is * s4 + ik * s6 + im * s7,
                           (double2*)out + is * ub2 + ik * ub4 + im * ub5,
                           p.maxp, p.npsmax, nio, z2, s5, ub3};
                g_variant->run(a, p.natom, s);
                check(cudaGetLastError(), "forward_projection", "launch");
            }
    check(cudaStreamSynchronize(s), "forward_projection", "cudaStreamSynchronize");
    return kOk;
}

// jw(3) = the nonlocal current of one spin and k-point; w(nio) = rocc * wtk. Returns a Status.
int current_projection(const void* zekr, const void* psi, const double* rxyz, const double* w, int nio,
                       long long z2, long long s5, long long zoff0, long long poff0, unsigned long long stream,
                       double* jw)
{
    using namespace cuda_stencil;
    static int memory = -1;
    if (memory < 0) memory = address_ok(zekr) && address_ok(psi) && address_ok(rxyz);
    if (!memory) return kMemory;
    Plan& p = g_plan;
    jw[0] = jw[1] = jw[2] = 0.0;
    if (p.natom == 0 || nio == 0) return kOk;
    const size_t npart = 3 * (size_t)p.natom * ((nio + NB - 1) / NB);
    if (p.nio != nio) {
        cudaFree(p.w); cudaFree(p.part);
        p.w = p.part = nullptr;
        p.nio = 0;
        if (cudaMalloc(&p.w, sizeof(double) * nio) != cudaSuccess
            || cudaMalloc(&p.part, sizeof(double) * npart) != cudaSuccess) {
            cudaGetLastError();
            return kMemory;
        }
        p.nio = nio;
    }
    cudaStream_t s = (cudaStream_t)stream;
    check(cudaMemcpyAsync(p.w, w, sizeof(double) * nio, cudaMemcpyHostToDevice, s), "current_projection", "cudaMemcpy");
    CurrentArgs a{{p.mps, p.nproj, p.l2g, p.goff, p.rinv, (const double2*)zekr + zoff0,
                   (const double2*)psi + poff0, nullptr, p.maxp, p.npsmax, nio, z2, s5, 0},
                  rxyz, p.w, p.part};
    g_variant->run_cur(a, p.natom, s);
    check(cudaGetLastError(), "current_projection", "launch");
    static std::vector<double> h;
    h.resize(npart);
    check(cudaMemcpyAsync(h.data(), p.part, sizeof(double) * npart, cudaMemcpyDeviceToHost, s),
          "current_projection", "cudaMemcpy");
    check(cudaStreamSynchronize(s), "current_projection", "cudaStreamSynchronize");
    for (size_t i = 0; i < npart; ++i) jw[i % 3] += h[i];  // block order, so deterministic
    return kOk;
}

} // extern "C"
