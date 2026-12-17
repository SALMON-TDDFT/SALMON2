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
// Nonlocal back-projection, htpsi(v,io) += sum_p zekr_uV(j,ilma_p) uVpsibox(ilma_p,io), owned by atom.
// The projectors of one atom share a support point list, so a block takes one atom and a group of
// orbitals, streams the atom's zekr_uV through shared memory, and keeps the atom's uVpsibox rows
// on chip. Atoms that share a grid point are launched in separate colours so no point is updated twice.
#include "cuda_stencil.h"
#include <cuda_pipeline.h>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace {

constexpr int NB = 16;      // orbitals per block
constexpr int J = 64;       // support points per streamed chunk
constexpr int TO = 4;       // orbitals per thread
constexpr int MAXP = 18;    // projectors per atom the shared rows hold
constexpr int NT = NB / TO * J;
constexpr size_t kSmem = sizeof(double2) * MAXP * (NB + 2 * J);

struct Plan {
    int natom = 0, npsmax = 0;
    std::vector<int> colstart;
    int *mps = nullptr, *nproj = nullptr, *ilma0 = nullptr, *vidx = nullptr;
    long long* goff = nullptr;                          // grid offsets, built for one htpsi shape
    const int* key_v2j = nullptr;
    int key_lb[3] = {0, 0, 0};
    long long key_s[2] = {0, 0};
};
Plan g;

struct Args {
    const int* __restrict__ mps; const int* __restrict__ nproj; const int* __restrict__ ilma0;
    const long long* __restrict__ goff;
    const double2* __restrict__ zekr; const double2* __restrict__ ubox; double2* __restrict__ htpsi;
    int npsmax, nio, nspin, nik;
    long long z2, z3, ub2, ub3, ub4, ub5, s4, s5, s6, s7, zoff0, hoff0;
};

__global__ void goff_kernel(const int* vidx, const int* v2j, long long n, int lb1, int lb2, int lb3,
                            long long s2, long long s3, long long* goff)
{
    const long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const int v = vidx[i];
    goff[i] = v < 0 ? 0 : (v2j[3 * v] - lb1) + (long long)(v2j[3 * v + 1] - lb2) * s2 + (long long)(v2j[3 * v + 2] - lb3) * s3;
}

// A block owns one atom and NB orbitals. Thread (lane, o0) updates point lane of each chunk for TO
// orbitals, adding the atom's projectors in ilma order.
__global__ void __launch_bounds__(NT) back_projection_atom_kernel(Args a, int first)
{
    extern __shared__ double2 smem[];
    double2* U = smem;                    // [NB][MAXP]
    double2* Z = U + NB * MAXP;           // [2][MAXP][J]

    const int ia = first + blockIdx.y, t = threadIdx.x;
    int q = blockIdx.z;
    const int isp = q % a.nspin; q /= a.nspin;
    const int ik = q % a.nik, im = q / a.nik;
    const int io0 = blockIdx.x * NB, no = min(NB, a.nio - io0);
    const int mps = a.mps[ia], np = a.nproj[ia], il0 = a.ilma0[ia];
    const long long* goff = a.goff + (long long)ia * a.npsmax;
    const double2* ub = a.ubox + isp * a.ub2 + ik * a.ub4 + im * a.ub5;
    const double2* zk = a.zekr + a.zoff0 + ik * a.z3;
    double2* hp = a.htpsi + a.hoff0 + isp * a.s4 + ik * a.s6 + im * a.s7;

    for (int e = t; e < NB * MAXP; e += NT) {
        const int o = e / MAXP, p = e % MAXP;
        if (o < no && p < np) __pipeline_memcpy_async(U + e, ub + (long long)(io0 + o) * a.ub3 + il0 + p, 16);
    }
    auto stage = [&](int j0, int buf) {
        const int nj = min(J, mps - j0);
        for (int e = t; e < MAXP * J; e += NT) {
            const int p = e / J, j = e % J;
            if (p < np && j < nj) __pipeline_memcpy_async(Z + buf * MAXP * J + e, zk + (long long)(il0 + p) * a.z2 + j0 + j, 16);
        }
        __pipeline_commit();
    };
    if (mps > 0) stage(0, 0);

    const int lane = t % J, o0 = t / J * TO;
    int buf = 0;
    for (int j0 = 0; j0 < mps; j0 += J, buf ^= 1) {
        __pipeline_wait_prior(0);
        __syncthreads();                  // this chunk has landed and the last one's buffer is free
        if (j0 + J < mps) stage(j0 + J, buf ^ 1);
        if (lane >= mps - j0 || o0 >= no) continue;
        double2* h = hp + goff[j0 + lane];
        double2 acc[TO], hv[TO];
#pragma unroll
        for (int o = 0; o < TO; ++o) {    // issue the htpsi reads before the projector loop
            acc[o] = make_double2(0.0, 0.0);
            if (o0 + o < no) hv[o] = h[(long long)(io0 + o0 + o) * a.s5];
        }
        const double2* Zb = Z + buf * MAXP * J + lane;
        for (int p = 0; p < np; ++p) {
            const double2 z = Zb[p * J];
#pragma unroll
            for (int o = 0; o < TO; ++o) {
                const double2 u = U[(o0 + o) * MAXP + p];
                acc[o].x = fma(z.x, u.x, fma(-z.y, u.y, acc[o].x));
                acc[o].y = fma(z.x, u.y, fma(z.y, u.x, acc[o].y));
            }
        }
#pragma unroll
        for (int o = 0; o < TO; ++o)
            if (o0 + o < no) h[(long long)(io0 + o0 + o) * a.s5] = make_double2(hv[o].x + acc[o].x, hv[o].y + acc[o].y);
    }
}

void release(Plan& p)
{
    cudaFree(p.mps); cudaFree(p.nproj); cudaFree(p.ilma0); cudaFree(p.vidx); cudaFree(p.goff);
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
                        "back_projection_atom", "cudaMemcpy");
    return true;
}

} // namespace

extern "C" {

// Groups the projectors by support point list and colours the atoms. Layouts as in back_projection_plan;
// returns kShape when the tables do not have the one-point-list-per-atom structure.
int back_projection_atom_plan(int max_vi, int kmax, const int* v2nlma, const int* k2ilma, const int* k2j)
{
    using namespace cuda_stencil;
    release(g);
    if (!device_ok()) return kDevice;
    if (kSmem > (size_t)device_attr(cudaDevAttrMaxSharedMemoryPerBlockOptin)) return kNoFit;
    int nl = 0;
    for (int v = 0; v < max_vi; ++v)
        for (int k = 0; k < std::max(0, v2nlma[v]); ++k) nl = std::max(nl, k2ilma[(size_t)k * max_vi + v]);
    std::vector<std::vector<int>> pts(nl);              // support point of each entry of a projector's column
    for (int v = 0; v < max_vi; ++v)
        for (int k = 0; k < std::min(kmax, std::max(0, v2nlma[v])); ++k) {
            const int il = k2ilma[(size_t)k * max_vi + v] - 1, j = k2j[(size_t)k * max_vi + v] - 1;
            if (j < 0) return kShape;
            if ((int)pts[il].size() <= j) pts[il].resize(j + 1, -1);
            pts[il][j] = v;
        }
    std::map<std::vector<int>, int> id;
    std::vector<std::vector<int>> atoms;
    for (int il = 0; il < nl; ++il) {
        if (pts[il].empty()) continue;
        auto it = id.find(pts[il]);
        if (it == id.end()) { it = id.emplace(pts[il], (int)atoms.size()).first; atoms.emplace_back(); }
        atoms[it->second].push_back(il);
    }
    const int natom = (int)atoms.size();
    std::map<int, std::vector<int>> owner;
    for (int ia = 0; ia < natom; ++ia) {
        const auto& L = atoms[ia];
        if (L.back() - L.front() + 1 != (int)L.size() || (int)L.size() > MAXP) return kShape;
        for (int v : pts[L[0]]) { if (v < 0) return kShape; owner[v].push_back(ia); }
    }
    std::vector<std::set<int>> adj(natom);
    for (auto& kv : owner)
        for (int i : kv.second) adj[i].insert(kv.second.begin(), kv.second.end());
    std::vector<int> col(natom, -1), order(natom);
    for (int ia = 0; ia < natom; ++ia) order[ia] = ia;
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return adj[x].size() > adj[y].size(); });
    int ncolor = 0;
    for (int ia : order) {                              // most-connected first keeps the colour count low
        std::set<int> used;
        for (int b : adj[ia]) used.insert(col[b]);
        int c = 0;
        while (used.count(c)) ++c;
        col[ia] = c;
        ncolor = std::max(ncolor, c + 1);
    }
    int npsmax = 0;
    for (auto& L : atoms) npsmax = std::max(npsmax, (int)pts[L[0]].size());
    std::vector<int> mps, np, il0, vidx;
    vidx.reserve((size_t)natom * npsmax);
    g.colstart.push_back(0);
    for (int c = 0; c < ncolor; ++c) {
        for (int ia = 0; ia < natom; ++ia) {
            if (col[ia] != c) continue;
            const auto& P = pts[atoms[ia][0]];
            vidx.insert(vidx.end(), P.begin(), P.end());
            vidx.insert(vidx.end(), npsmax - P.size(), -1);
            mps.push_back((int)P.size()); np.push_back((int)atoms[ia].size()); il0.push_back(atoms[ia][0]);
        }
        g.colstart.push_back((int)mps.size());
    }
    g.natom = natom;
    g.npsmax = npsmax;
    if (!(upload(g.mps, mps) && upload(g.nproj, np) && upload(g.ilma0, il0) && upload(g.vidx, vidx))
        || cudaMalloc(&g.goff, sizeof(long long) * vidx.size()) != cudaSuccess) {
        cudaGetLastError();
        release(g);
        return kMemory;
    }
    check(cudaFuncSetAttribute(back_projection_atom_kernel, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)kSmem),
          "back_projection_atom", "cudaFuncSetAttribute");
    return kOk;
}

// Same arguments as back_projection(); enqueues on the stream without waiting.
int back_projection_atom(const void* zekr, const void* ubox, void* htpsi, const int* v2j,
                         int nspin, int nio, int nik, int nim,
                         long long ub2, long long ub3, long long ub4, long long ub5, long long z2, long long z3,
                         int lb1, int lb2, int lb3, long long s2, long long s3, long long s4, long long s5,
                         long long s6, long long s7, long long zoff0, long long hoff0, unsigned long long stream)
{
    using namespace cuda_stencil;
    if (g.natom == 0) return kShape;
    cudaStream_t s = (cudaStream_t)stream;
    if (g.key_v2j != v2j || g.key_lb[0] != lb1 || g.key_lb[1] != lb2 || g.key_lb[2] != lb3
        || g.key_s[0] != s2 || g.key_s[1] != s3) {
        const long long n = (long long)g.natom * g.npsmax;
        goff_kernel<<<(int)((n + 255) / 256), 256, 0, s>>>(g.vidx, v2j, n, lb1, lb2, lb3, s2, s3, g.goff);
        g.key_v2j = v2j; g.key_lb[0] = lb1; g.key_lb[1] = lb2; g.key_lb[2] = lb3; g.key_s[0] = s2; g.key_s[1] = s3;
    }
    Args a{g.mps, g.nproj, g.ilma0, g.goff, (const double2*)zekr, (const double2*)ubox, (double2*)htpsi,
           g.npsmax, nio, nspin, nik, z2, z3, ub2, ub3, ub4, ub5, s4, s5, s6, s7, zoff0, hoff0};
    const int nz = nspin * nik * nim;
    for (int c = 0; c + 1 < (int)g.colstart.size(); ++c)
        back_projection_atom_kernel<<<dim3((nio + NB - 1) / NB, g.colstart[c + 1] - g.colstart[c], nz), NT, kSmem, s>>>(
            a, g.colstart[c]);
    check(cudaGetLastError(), "back_projection_atom", "launch");
    return kOk;
}

} // extern "C"
