/*
 * Multi-threaded C11 CPU Deterministic Witness Constructor and IEEE-754 FE_UPWARD
 * Bellman Certifier for C_12a (Beardwood-Halton-Hammersley Planar Euclidean TSP UB).
 *
 * Implements block Gauss-Seidel relative value iteration over the window-w
 * strip-TSP Markov decision process with vertical reflection symmetry, dyadic
 * fixed-point potential quantization, and hardware-directed FE_UPWARD certification.
 *
 * Build with strict IEEE-754 rounding flags:
 *   gcc -O3 -std=c11 -fno-fast-math -ffp-contract=off -frounding-math \
 *       -Wall -Wextra -pthread c12a_strip_mdp_cpu.c -lm -o c12a_strip_mdp_cpu
 *
 * Usage:
 *   ./c12a_strip_mdp_cpu <tables.bin> <sweeps> <use_u16> <dump_prefix|none> \
 *       [omega=0.90] [sym_y=1] [nthreads=8] [--init-witness <path>] [--skip-cert]
 */
#define _POSIX_C_SOURCE 200809L
#if defined(__clang__) || defined(_MSC_VER)
#pragma STDC FENV_ACCESS ON
#endif

#include <fenv.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAX_THREADS 128

typedef struct {
    int32_t atype; /* 0=shift, 1=edge(0,u), 2=pair(0,u,v), 3=skip_side, 4=spur(0,u) */
    int32_t u;
    int32_t v;
    int32_t nt;
    int32_t nt_local;
} Action;

typedef struct {
    int32_t w, Ng, Ny, T, skip_mask, allow_spur;
    double W;
    int32_t n_g, n_y, Ng_tail, Ny_tail, Ng_tail_div, Ny_tail_div;
    int32_t sym_y, Ny_half;
    int64_t slice_size, total_states;
    double pg[16], py[16], side[16];
    double pg_hi[16], py_hi[16];
    float pg_f[16], py_f[16], side_f[16];
    Action *acts_by_tid[1024];
    int32_t *uniq_nt_by_tid[1024];
    int n_acts[1024];
    int n_uniq[1024];
    double *dist_d[7];
    float *dist_f[7];
    float *V_f;
    uint16_t *V_u16;
    float *V_slice;
    int use_u16;
    float u16_scale;
    float inv_u16_f;
    double inv_u16_d;
} MdpCtx;

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline float read_V_f(const MdpCtx *m, int64_t idx) {
    return m->use_u16 ? ((float)m->V_u16[idx] * m->inv_u16_f) : m->V_f[idx];
}

static inline double read_V_d(const MdpCtx *m, int64_t idx) {
    return m->use_u16 ? ((double)m->V_u16[idx] * m->inv_u16_d) : (double)m->V_f[idx];
}

typedef struct {
    const MdpCtx *m;
    int tid;
    int64_t b_beg, b_end;
    float glo, ghi;
} ViSliceJob;

static void *vi_slice_worker(void *arg) {
    ViSliceJob *j = (ViSliceJob *)arg;
    const MdpCtx *m = j->m;
    int tid = j->tid;
    int w = m->w, Ng = m->Ng, Ny = m->Ny, Ny_half = m->Ny_half, sym_y = m->sym_y;
    int n_g = m->n_g, n_y = m->n_y;
    int NgNy = Ng * Ny_half;
    int n_acts = m->n_acts[tid];
    int n_uniq = m->n_uniq[tid];
    const Action *acts = m->acts_by_tid[tid];
    const int32_t *uniq_nt = m->uniq_nt_by_tid[tid];
    const float *d1 = m->dist_f[1], *d2 = m->dist_f[2], *d3 = m->dist_f[3];
    const float *d4 = m->dist_f[4], *d5 = m->dist_f[5], *d6 = m->dist_f[6];
    const float *d_last = (w == 5) ? d4 : ((w == 6) ? d5 : d6);

    float acc_arr[128];
    float ecost_fixed[128][6];
    int32_t gidx_last_base[16];
    float vnext_u[32];
    float glo = 1e30f, ghi = -1e30f;

    for (int64_t b = j->b_beg; b < j->b_end; ++b) {
        int64_t g_tail = b / m->Ny_tail;
        int64_t y_tail = b % m->Ny_tail;

        int g_arr[6], y_arr[7];
        int tmp = (int)g_tail;
        for (int k = n_g - 2; k >= 0; --k) { g_arr[k] = tmp % Ng; tmp /= Ng; }
        tmp = (int)y_tail;
        for (int k = n_y - 2; k >= 0; --k) { y_arr[k] = tmp % Ny; tmp /= Ny; }

        int next_g1 = (int)(g_tail / m->Ng_tail_div);
        int next_gt_base = (int)(g_tail % m->Ng_tail_div) * Ng;
        int next_y0 = (int)(y_tail / m->Ny_tail_div);
        int next_yt_base = (int)(y_tail % m->Ny_tail_div) * Ny;
        int do_reflect = (sym_y && next_y0 >= Ny_half);
        int eff_next_y0 = do_reflect ? (Ny - 1 - next_y0) : next_y0;

        for (int g1 = 0; g1 < Ng; ++g1) {
            int32_t gb = g1;
            for (int k = 0; k < n_g - 1; ++k) gb = gb * Ng + g_arr[k];
            gidx_last_base[g1] = gb * Ng;
        }
        for (int xy = 0; xy < NgNy; ++xy) {
            int g1 = xy / Ny_half, y0 = xy % Ny_half;
            int32_t gidx = g1;
            ecost_fixed[xy][1] = d1[(gidx * Ny + y0) * Ny + y_arr[0]];
            if (n_g >= 2) { gidx = gidx * Ng + g_arr[0]; ecost_fixed[xy][2] = d2[(gidx * Ny + y0) * Ny + y_arr[1]]; }
            if (n_g >= 3) { gidx = gidx * Ng + g_arr[1]; ecost_fixed[xy][3] = d3[(gidx * Ny + y0) * Ny + y_arr[2]]; }
            if (n_g >= 4) { gidx = gidx * Ng + g_arr[2]; ecost_fixed[xy][4] = d4[(gidx * Ny + y0) * Ny + y_arr[3]]; }
            if (n_g >= 5) { gidx = gidx * Ng + g_arr[3]; ecost_fixed[xy][5] = d5[(gidx * Ny + y0) * Ny + y_arr[4]]; }
            acc_arr[xy] = 0.0f;
        }

        for (int gn = 0; gn < Ng; ++gn) {
            float pg = m->pg_f[gn];
            int next_gt = next_gt_base + gn;
            for (int yn = 0; yn < Ny; ++yn) {
                int next_yt = next_yt_base + yn;
                int eff_next_yt = do_reflect ? (m->Ny_tail - 1 - next_yt) : next_yt;
                int64_t next_local = (((int64_t)next_gt * m->Ny_tail + eff_next_yt) * Ng + next_g1) * Ny_half + eff_next_y0;
                for (int ui = 0; ui < n_uniq; ++ui) {
                    int64_t addr = (int64_t)uniq_nt[ui] * m->slice_size + next_local;
                    vnext_u[ui] = read_V_f(m, addr);
                }
                float wt = pg * m->py_f[yn];
                for (int xy = 0; xy < NgNy; ++xy) {
                    int g1 = xy / Ny_half, y0 = xy % Ny_half;
                    int32_t gidx_last = gidx_last_base[g1] + gn;
                    float e_last = d_last[(gidx_last * Ny + y0) * Ny + yn];
                    float best_q = 1e30f;
                    for (int ai = 0; ai < n_acts; ++ai) {
                        Action a = acts[ai];
                        float vn = vnext_u[a.nt_local];
                        float q;
                        if (a.atype == 0) {
                            q = vn;
                        } else if (a.atype == 3) {
                            if (!(m->skip_mask & (1 << y0))) continue;
                            q = m->side_f[y0] + vn;
                        } else if (a.atype == 4) {
                            int yu = (a.u < n_y) ? y_arr[a.u - 1] : yn;
                            if (a.v == 0 && (m->skip_mask & (1 << yu))) continue;
                            float cu = (a.u <= n_g) ? ecost_fixed[xy][a.u] : e_last;
                            q = 2.0f * cu + vn;
                        } else if (a.atype == 1) {
                            float cu = (a.u <= n_g) ? ecost_fixed[xy][a.u] : e_last;
                            q = cu + vn;
                        } else {
                            float cu = (a.u <= n_g) ? ecost_fixed[xy][a.u] : e_last;
                            float cv = (a.v <= n_g) ? ecost_fixed[xy][a.v] : e_last;
                            q = cu + cv + vn;
                        }
                        if (q < best_q) best_q = q;
                    }
                    acc_arr[xy] += wt * best_q;
                }
            }
        }

        int64_t local_base = b * (int64_t)NgNy;
        int64_t global_base = (int64_t)tid * m->slice_size + local_base;
        for (int xy = 0; xy < NgNy; ++xy) {
            m->V_slice[local_base + xy] = acc_arr[xy];
            float diff = acc_arr[xy] - read_V_f(m, global_base + xy);
            if (diff < glo) glo = diff;
            if (diff > ghi) ghi = diff;
        }
    }
    j->glo = glo;
    j->ghi = ghi;
    return NULL;
}

typedef struct {
    MdpCtx *m;
    int tid;
    int64_t beg, end;
    float shift, omega;
} WriteBackJob;

static void *write_back_worker(void *arg) {
    WriteBackJob *j = (WriteBackJob *)arg;
    MdpCtx *m = j->m;
    int64_t slice_off = (int64_t)j->tid * m->slice_size;
    float scale = m->u16_scale;
    float inv_scale = m->inv_u16_f;
    float shift = j->shift;
    float omega = j->omega;
    int damped = (omega < 0.9999f);

    if (m->use_u16) {
        uint16_t *Vu = m->V_u16 + slice_off;
        for (int64_t i = j->beg; i < j->end; ++i) {
            float new_v = m->V_slice[i] - shift;
            if (damped) {
                float old_v = (float)Vu[i] * inv_scale;
                new_v = old_v + omega * (new_v - old_v);
            }
            float scaled = rintf(new_v * scale);
            if (scaled < 0.0f) scaled = 0.0f;
            if (scaled > 65535.0f) scaled = 65535.0f;
            Vu[i] = (uint16_t)scaled;
        }
    } else {
        float *Vf = m->V_f + slice_off;
        for (int64_t i = j->beg; i < j->end; ++i) {
            float new_v = m->V_slice[i] - shift;
            if (damped) {
                float old_v = Vf[i];
                new_v = old_v + omega * (new_v - old_v);
            }
            Vf[i] = new_v;
        }
    }
    return NULL;
}

typedef struct {
    MdpCtx *m;
    int64_t beg, end;
    float vmin, vmax;
    float shift_val, q_scale;
    int mode; /* 0=minmax, 1=shift_quant, 2=shift_up_u16 */
    uint16_t add_ticks;
} VecOpJob;

static void *vec_op_worker(void *arg) {
    VecOpJob *j = (VecOpJob *)arg;
    MdpCtx *m = j->m;
    if (j->mode == 0) {
        float mn = 1e30f, mx = -1e30f;
        if (m->use_u16) {
            uint16_t umn = 65535u, umx = 0u;
            for (int64_t i = j->beg; i < j->end; ++i) {
                uint16_t v = m->V_u16[i];
                if (v < umn) umn = v;
                if (v > umx) umx = v;
            }
            mn = (float)umn * m->inv_u16_f;
            mx = (float)umx * m->inv_u16_f;
        } else {
            for (int64_t i = j->beg; i < j->end; ++i) {
                float v = m->V_f[i];
                if (v < mn) mn = v;
                if (v > mx) mx = v;
            }
        }
        j->vmin = mn;
        j->vmax = mx;
    } else if (j->mode == 1) {
        if (m->use_u16) {
            int sub_ticks = (int)lrintf(j->shift_val * j->q_scale);
            for (int64_t i = j->beg; i < j->end; ++i) {
                int v = (int)m->V_u16[i] - sub_ticks;
                if (v < 0) v = 0;
                if (v > 65535) v = 65535;
                m->V_u16[i] = (uint16_t)v;
            }
        } else {
            for (int64_t i = j->beg; i < j->end; ++i) {
                float v = m->V_f[i] - j->shift_val;
                if (v < 0.0f) v = 0.0f;
                m->V_f[i] = rintf(v * j->q_scale) / j->q_scale;
            }
        }
    } else if (j->mode == 2 && m->use_u16) {
        uint16_t add = j->add_ticks;
        for (int64_t i = j->beg; i < j->end; ++i) {
            uint32_t v = (uint32_t)m->V_u16[i] + (uint32_t)add;
            m->V_u16[i] = (uint16_t)(v > 65535u ? 65535u : v);
        }
    }
    return NULL;
}

static void checked_pthread_create(pthread_t *th, void *(*fn)(void *), void *arg) {
    int rc = pthread_create(th, NULL, fn, arg);
    if (rc != 0) {
        fprintf(stderr, "FATAL: pthread_create failed (rc=%d)\n", rc);
        exit(1);
    }
}

static void checked_pthread_join(pthread_t th) {
    int rc = pthread_join(th, NULL);
    if (rc != 0) {
        fprintf(stderr, "FATAL: pthread_join failed (rc=%d)\n", rc);
        exit(1);
    }
}

static void find_minmax_V(MdpCtx *m, int nthreads, float *out_mn, float *out_mx) {
    pthread_t th[MAX_THREADS];
    VecOpJob jobs[MAX_THREADS];
    for (int t = 0; t < nthreads; ++t) {
        memset(&jobs[t], 0, sizeof(VecOpJob));
        jobs[t].m = m;
        jobs[t].beg = (m->total_states * (int64_t)t) / (int64_t)nthreads;
        jobs[t].end = (m->total_states * (int64_t)(t + 1)) / (int64_t)nthreads;
        jobs[t].mode = 0;
        checked_pthread_create(&th[t], vec_op_worker, &jobs[t]);
    }
    float mn = 1e30f, mx = -1e30f;
    for (int t = 0; t < nthreads; ++t) {
        checked_pthread_join(th[t]);
        if (jobs[t].vmin < mn) mn = jobs[t].vmin;
        if (jobs[t].vmax > mx) mx = jobs[t].vmax;
    }
    *out_mn = mn;
    *out_mx = mx;
}

typedef struct {
    const MdpCtx *m;
    int tid_beg, tid_end;
    double gmax, gmin;
    int fe_ok;
    int nonfinite_err;
} CertFeJob;

static void *cert_fe_worker(void *arg) {
    CertFeJob *j = (CertFeJob *)arg;
    const MdpCtx *m = j->m;
    volatile double one = 1.0, three = 3.0;
    fesetround(FE_UPWARD);   volatile double up = one / three;
    fesetround(FE_DOWNWARD); volatile double dn = one / three;
    j->fe_ok = (up > dn);
    if (!j->fe_ok) return NULL;
    fesetround(FE_UPWARD);

    int w = m->w, Ng = m->Ng, Ny = m->Ny, Ny_half = m->Ny_half, sym_y = m->sym_y;
    int n_g = m->n_g, n_y = m->n_y;
    int NgNy = Ng * Ny_half;
    int64_t n_blocks = (int64_t)m->Ng_tail * m->Ny_tail;
    const double *d1 = m->dist_d[1], *d2 = m->dist_d[2], *d3 = m->dist_d[3];
    const double *d4 = m->dist_d[4], *d5 = m->dist_d[5], *d6 = m->dist_d[6];
    const double *d_last = (w == 5) ? d4 : ((w == 6) ? d5 : d6);

    double acc_arr[128];
    double ecost_fixed[128][6];
    int32_t gidx_last_base[16];
    double vnext_u[32];
    double gmax = -1e300, gmin = 1e300;
    int nonfinite_err = 0;

    for (int tid = j->tid_beg; tid < j->tid_end; ++tid) {
        int n_acts = m->n_acts[tid];
        int n_uniq = m->n_uniq[tid];
        const Action *acts = m->acts_by_tid[tid];
        const int32_t *uniq_nt = m->uniq_nt_by_tid[tid];

        for (int64_t b = 0; b < n_blocks; ++b) {
            int64_t g_tail = b / m->Ny_tail;
            int64_t y_tail = b % m->Ny_tail;
            int g_arr[6], y_arr[7];
            int tmp = (int)g_tail;
            for (int k = n_g - 2; k >= 0; --k) { g_arr[k] = tmp % Ng; tmp /= Ng; }
            tmp = (int)y_tail;
            for (int k = n_y - 2; k >= 0; --k) { y_arr[k] = tmp % Ny; tmp /= Ny; }

            int next_g1 = (int)(g_tail / m->Ng_tail_div);
            int next_gt_base = (int)(g_tail % m->Ng_tail_div) * Ng;
            int next_y0 = (int)(y_tail / m->Ny_tail_div);
            int next_yt_base = (int)(y_tail % m->Ny_tail_div) * Ny;
            int do_reflect = (sym_y && next_y0 >= Ny_half);
            int eff_next_y0 = do_reflect ? (Ny - 1 - next_y0) : next_y0;

            for (int g1 = 0; g1 < Ng; ++g1) {
                int32_t gb = g1;
                for (int k = 0; k < n_g - 1; ++k) gb = gb * Ng + g_arr[k];
                gidx_last_base[g1] = gb * Ng;
            }
            for (int xy = 0; xy < NgNy; ++xy) {
                int g1 = xy / Ny_half, y0 = xy % Ny_half;
                int32_t gidx = g1;
                ecost_fixed[xy][1] = d1[(gidx * Ny + y0) * Ny + y_arr[0]];
                if (n_g >= 2) { gidx = gidx * Ng + g_arr[0]; ecost_fixed[xy][2] = d2[(gidx * Ny + y0) * Ny + y_arr[1]]; }
                if (n_g >= 3) { gidx = gidx * Ng + g_arr[1]; ecost_fixed[xy][3] = d3[(gidx * Ny + y0) * Ny + y_arr[2]]; }
                if (n_g >= 4) { gidx = gidx * Ng + g_arr[2]; ecost_fixed[xy][4] = d4[(gidx * Ny + y0) * Ny + y_arr[3]]; }
                if (n_g >= 5) { gidx = gidx * Ng + g_arr[3]; ecost_fixed[xy][5] = d5[(gidx * Ny + y0) * Ny + y_arr[4]]; }
                acc_arr[xy] = 0.0;
            }

            for (int gn = 0; gn < Ng; ++gn) {
                double pg = m->pg_hi[gn];
                int next_gt = next_gt_base + gn;
                for (int yn = 0; yn < Ny; ++yn) {
                    int next_yt = next_yt_base + yn;
                    int eff_next_yt = do_reflect ? (m->Ny_tail - 1 - next_yt) : next_yt;
                    int64_t next_local = (((int64_t)next_gt * m->Ny_tail + eff_next_yt) * Ng + next_g1) * Ny_half + eff_next_y0;
                    for (int ui = 0; ui < n_uniq; ++ui) {
                        int64_t addr = (int64_t)uniq_nt[ui] * m->slice_size + next_local;
                        vnext_u[ui] = read_V_d(m, addr);
                    }
                    double wt = pg * m->py_hi[yn];
                    for (int xy = 0; xy < NgNy; ++xy) {
                        int g1 = xy / Ny_half, y0 = xy % Ny_half;
                        int32_t gidx_last = gidx_last_base[g1] + gn;
                        double e_last = d_last[(gidx_last * Ny + y0) * Ny + yn];
                        double best_q = 1e300;
                        for (int ai = 0; ai < n_acts; ++ai) {
                            Action a = acts[ai];
                            double vn = vnext_u[a.nt_local];
                            double q;
                            if (a.atype == 0) {
                                q = vn;
                            } else if (a.atype == 3) {
                                if (!(m->skip_mask & (1 << y0))) continue;
                                q = m->side[y0] + vn;
                            } else if (a.atype == 4) {
                                int yu = (a.u < n_y) ? y_arr[a.u - 1] : yn;
                                if (a.v == 0 && (m->skip_mask & (1 << yu))) continue;
                                double cu = (a.u <= n_g) ? ecost_fixed[xy][a.u] : e_last;
                                q = 2.0 * cu + vn;
                            } else if (a.atype == 1) {
                                double cu = (a.u <= n_g) ? ecost_fixed[xy][a.u] : e_last;
                                q = cu + vn;
                            } else {
                                double cu = (a.u <= n_g) ? ecost_fixed[xy][a.u] : e_last;
                                double cv = (a.v <= n_g) ? ecost_fixed[xy][a.v] : e_last;
                                q = (cu + cv) + vn;
                            }
                            if (q < best_q) best_q = q;
                        }
                        acc_arr[xy] += wt * best_q;
                    }
                }
            }

            int64_t base_addr = (int64_t)tid * m->slice_size + b * (int64_t)NgNy;
            for (int xy = 0; xy < NgNy; ++xy) {
                double vs = read_V_d(m, base_addr + xy);
                double gs = acc_arr[xy] - vs;
                if (!isfinite(vs) || !isfinite(acc_arr[xy]) || !isfinite(gs)) {
                    nonfinite_err = 1;
                    continue;
                }
                if (gs > gmax) gmax = gs;
                if (gs < gmin) gmin = gs;
            }
        }
    }
    fesetround(FE_TONEAREST);
    j->gmax = gmax;
    j->gmin = gmin;
    j->nonfinite_err = nonfinite_err;
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr,
                "Usage: %s <tables.bin> <sweeps> <use_u16> <dump_prefix|none> "
                "[omega=0.90] [sym_y=1] [nthreads=8] [--init-witness <path>] [--skip-cert]\n",
                argv[0]);
        return 1;
    }
    const char *tab_path = argv[1];
    int sweeps = atoi(argv[2]);
    int use_u16 = atoi(argv[3]);
    const char *dump_prefix = argv[4];
    float omega = 0.90f;
    int req_sym_y = 1;
    int nthreads = 8;
    const char *init_wit = NULL;
    int skip_cert = 0;

    int pos_idx = 0;
    for (int i = 5; i < argc; ++i) {
        if (strcmp(argv[i], "--init-witness") == 0 && i + 1 < argc) {
            init_wit = argv[++i];
        } else if (strcmp(argv[i], "--skip-cert") == 0) {
            skip_cert = 1;
        } else {
            if (pos_idx == 0) omega = (float)atof(argv[i]);
            else if (pos_idx == 1) req_sym_y = atoi(argv[i]);
            else if (pos_idx == 2) nthreads = atoi(argv[i]);
            pos_idx++;
        }
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > MAX_THREADS) nthreads = MAX_THREADS;

    MdpCtx m;
    memset(&m, 0, sizeof(m));
    m.use_u16 = use_u16;

    FILE *fp = fopen(tab_path, "rb");
    if (!fp) { perror("fopen tables"); return 1; }
    char magic[4];
    if (fread(magic, 1, 4, fp) != 4 || memcmp(magic, "C12A", 4) != 0) {
        fprintf(stderr, "Invalid table magic\n");
        return 1;
    }
    if (fread(&m.w, 4, 1, fp) != 1 || fread(&m.Ng, 4, 1, fp) != 1 || fread(&m.Ny, 4, 1, fp) != 1 ||
        fread(&m.T, 4, 1, fp) != 1 || fread(&m.skip_mask, 4, 1, fp) != 1 ||
        fread(&m.allow_spur, 4, 1, fp) != 1 || fread(&m.W, 8, 1, fp) != 1) return 1;

    m.n_g = m.w - 2;
    m.n_y = m.w - 1;
    m.Ng_tail = 1; for (int i = 0; i < m.n_g - 1; ++i) m.Ng_tail *= m.Ng;
    m.Ny_tail = 1; for (int i = 0; i < m.n_y - 1; ++i) m.Ny_tail *= m.Ny;
    m.Ng_tail_div = m.Ng_tail / m.Ng;
    m.Ny_tail_div = m.Ny_tail / m.Ny;
    m.sym_y = req_sym_y;
    m.Ny_half = m.sym_y ? ((m.Ny + 1) / 2) : m.Ny;
    m.slice_size = (int64_t)m.Ng_tail * m.Ng * m.Ny_tail * m.Ny_half;
    m.total_states = (int64_t)m.T * m.slice_size;
    m.u16_scale = (m.w >= 7) ? 2048.0f : 4096.0f;
    m.inv_u16_f = 1.0f / m.u16_scale;
    m.inv_u16_d = 1.0 / (double)m.u16_scale;

    if (fread(m.pg, 8, (size_t)m.Ng, fp) != (size_t)m.Ng) return 1;
    if (fread(m.py, 8, (size_t)m.Ny, fp) != (size_t)m.Ny) return 1;
    if (fread(m.side, 8, (size_t)m.Ny, fp) != (size_t)m.Ny) return 1;
    if (m.w < 4 || m.w > 7 || m.Ng < 2 || m.Ng > 15 || m.Ny < 3 || m.Ny > 15 || m.T < 1) {
        fprintf(stderr, "Invalid table header dimensions: w=%d Ng=%d Ny=%d T=%d\n", m.w, m.Ng, m.Ny, m.T);
        return 2;
    }
    int32_t outer_skip_mask = (1 << 0) | (1 << (m.Ny - 1));
    if (m.skip_mask != 0 && m.skip_mask != outer_skip_mask) {
        fprintf(stderr, "Error: invalid skip_mask=0x%x (only 0x0 or outer-bin mask 0x%x permitted)\n",
                m.skip_mask, outer_skip_mask);
        return 2;
    }
    if (m.sym_y) {
        for (int y = 0; y < m.Ny; ++y) {
            int ry = m.Ny - 1 - y;
            if (fabs(m.py[y] - m.py[ry]) > 1e-12 || fabs(m.side[y] - m.side[ry]) > 1e-11 ||
                (((m.skip_mask >> y) & 1) != ((m.skip_mask >> ry) & 1))) {
                fprintf(stderr, "Error: sym_y=1 requested on asymmetric table (y=%d vs %d)\n", y, ry);
                return 2;
            }
        }
    }
    fesetround(FE_UPWARD);
    for (int i = 0; i < m.Ng; ++i) m.pg_hi[i] = m.pg[i] + 1e-14;
    for (int i = 0; i < m.Ny; ++i) m.py_hi[i] = m.py[i] + 1e-14;
    fesetround(FE_TONEAREST);
    for (int i = 0; i < m.Ng; ++i) m.pg_f[i] = (float)m.pg[i];
    for (int i = 0; i < m.Ny; ++i) {
        m.py_f[i] = (float)m.py[i];
        m.side_f[i] = (float)m.side[i];
    }

    int32_t *trans_off = (int32_t *)malloc((size_t)(m.T + 1) * sizeof(int32_t));
    if (fread(trans_off, 4, (size_t)(m.T + 1), fp) != (size_t)(m.T + 1)) return 1;
    int32_t total_acts = 0;
    if (fread(&total_acts, 4, 1, fp) != 1) return 1;
    int32_t *raw_acts = (int32_t *)malloc((size_t)total_acts * 4 * sizeof(int32_t));
    if (fread(raw_acts, 4, (size_t)total_acts * 4, fp) != (size_t)total_acts * 4) return 1;

    for (int tid = 0; tid < m.T; ++tid) {
        int a0 = trans_off[tid], a1 = trans_off[tid + 1];
        int na = a1 - a0;
        Action *av = (Action *)malloc((size_t)na * sizeof(Action));
        int32_t *uv = (int32_t *)malloc((size_t)na * sizeof(int32_t));
        int nu = 0;
        for (int i = 0; i < na; ++i) {
            int a = a0 + i;
            av[i].atype = raw_acts[a * 4 + 0];
            av[i].u     = raw_acts[a * 4 + 1];
            av[i].v     = raw_acts[a * 4 + 2];
            av[i].nt    = raw_acts[a * 4 + 3];
            int pos = -1;
            for (int k = 0; k < nu; ++k) if (uv[k] == av[i].nt) { pos = k; break; }
            if (pos < 0) { pos = nu; uv[nu++] = av[i].nt; }
            av[i].nt_local = pos;
        }
        m.acts_by_tid[tid] = av;
        m.uniq_nt_by_tid[tid] = uv;
        m.n_acts[tid] = na;
        m.n_uniq[tid] = nu;
    }
    free(trans_off);
    free(raw_acts);

    int64_t gpow = 1;
    for (int span = 1; span < m.w; ++span) {
        gpow *= m.Ng;
        int64_t cnt = gpow * m.Ny * m.Ny;
        m.dist_d[span] = (double *)malloc((size_t)cnt * sizeof(double));
        m.dist_f[span] = (float *)malloc((size_t)cnt * sizeof(float));
        if (fread(m.dist_d[span], 8, (size_t)cnt, fp) != (size_t)cnt) return 1;
        if (m.sym_y) {
            for (int64_t g = 0; g < gpow; ++g)
                for (int y1 = 0; y1 < m.Ny; ++y1)
                    for (int y2 = 0; y2 < m.Ny; ++y2)
                        if (fabs(m.dist_d[span][(g * m.Ny + y1) * m.Ny + y2] -
                                 m.dist_d[span][(g * m.Ny + (m.Ny - 1 - y1)) * m.Ny + (m.Ny - 1 - y2)]) > 1e-11) {
                            fprintf(stderr, "Error: sym_y=1 requested on asymmetric distance table\n");
                            return 2;
                        }
        }
        for (int64_t i = 0; i < cnt; ++i) m.dist_f[span][i] = (float)m.dist_d[span][i];
    }
    fclose(fp);

    double mem_gb = (double)m.total_states * (use_u16 ? 2.0 : 4.0) / 1e9;
    printf("=== C11 CPU C_12a BHH Strip-TSP MDP Constructor ===\n");
    printf("  w=%d W=%.6f Ng=%d Ny=%d (Ny_half=%d sym_y=%d) T=%d skip_mask=0x%x spur=%d\n",
           m.w, m.W, m.Ng, m.Ny, m.Ny_half, m.sym_y, m.T, m.skip_mask, m.allow_spur);
    printf("  slice_size=%lld total_states=%lld mem_V=%.2f GB (%s) omega=%.2f threads=%d\n",
           (long long)m.slice_size, (long long)m.total_states, mem_gb,
           use_u16 ? "u16/4096" : "fp32", omega, nthreads);
    fflush(stdout);

    double t0 = wall_sec();
    if (use_u16) {
        m.V_u16 = (uint16_t *)calloc((size_t)m.total_states, sizeof(uint16_t));
        if (!m.V_u16) { fprintf(stderr, "OOM allocating V_u16\n"); return 1; }
    } else {
        m.V_f = (float *)calloc((size_t)m.total_states, sizeof(float));
        if (!m.V_f) { fprintf(stderr, "OOM allocating V_f\n"); return 1; }
    }
    m.V_slice = (float *)malloc((size_t)m.slice_size * sizeof(float));
    if (!m.V_slice) { fprintf(stderr, "OOM allocating V_slice\n"); return 1; }

    int warm_started = 0;
    if (init_wit != NULL) {
        FILE *fin = fopen(init_wit, "rb");
        if (!fin) { perror("fopen init_witness"); return 2; }
        size_t esz = use_u16 ? sizeof(uint16_t) : sizeof(float);
        void *dst = use_u16 ? (void *)m.V_u16 : (void *)m.V_f;
        size_t nr = fread(dst, esz, (size_t)m.total_states, fin);
        fclose(fin);
        if ((int64_t)nr != m.total_states) {
            fprintf(stderr, "Short read on %s: %zu vs %lld\n", init_wit, nr, (long long)m.total_states);
            return 2;
        }
        float wmn, wmx;
        find_minmax_V(&m, nthreads, &wmn, &wmx);
        printf("  Loaded initial witness %s: V in [%.4f, %.4f] (%.2fs)\n",
               init_wit, wmn, wmx, wall_sec() - t0);
        if (use_u16 && wmn < 0.5f && (wmx + 1.0f) * m.u16_scale < 65000.0f) {
            pthread_t th[MAX_THREADS];
            VecOpJob jobs[MAX_THREADS];
            uint16_t add_t = (uint16_t)lrintf(m.u16_scale);
            for (int t = 0; t < nthreads; ++t) {
                memset(&jobs[t], 0, sizeof(VecOpJob));
                jobs[t].m = &m;
                jobs[t].beg = (m.total_states * (int64_t)t) / (int64_t)nthreads;
                jobs[t].end = (m.total_states * (int64_t)(t + 1)) / (int64_t)nthreads;
                jobs[t].mode = 2;
                jobs[t].add_ticks = add_t;
                checked_pthread_create(&th[t], vec_op_worker, &jobs[t]);
            }
            for (int t = 0; t < nthreads; ++t) checked_pthread_join(th[t]);
            printf("  Applied gauge shift +1.0000 for uint16 headroom before sweep\n");
        }
        fflush(stdout);
        warm_started = 1;
    }

    int64_t n_blocks_total = (int64_t)m.Ng_tail * m.Ny_tail;
    float shift_est = 0.84f;

    for (int sw = 1; sw <= sweeps; ++sw) {
        float glo = 1e30f, ghi = -1e30f;

        for (int tid = m.T - 1; tid >= 0; --tid) {
            pthread_t th[MAX_THREADS];
            ViSliceJob jobs[MAX_THREADS];
            for (int t = 0; t < nthreads; ++t) {
                memset(&jobs[t], 0, sizeof(ViSliceJob));
                jobs[t].m = &m;
                jobs[t].tid = tid;
                jobs[t].b_beg = (n_blocks_total * (int64_t)t) / (int64_t)nthreads;
                jobs[t].b_end = (n_blocks_total * (int64_t)(t + 1)) / (int64_t)nthreads;
                checked_pthread_create(&th[t], vi_slice_worker, &jobs[t]);
            }
            float sglo = 1e30f, sghi = -1e30f;
            for (int t = 0; t < nthreads; ++t) {
                checked_pthread_join(th[t]);
                if (jobs[t].glo < sglo) sglo = jobs[t].glo;
                if (jobs[t].ghi > sghi) sghi = jobs[t].ghi;
            }
            if (sglo < glo) glo = sglo;
            if (sghi > ghi) ghi = sghi;

            if (warm_started && sw == 1 && tid == m.T - 1) {
                shift_est = 0.5f * (sglo + sghi);
            }

            WriteBackJob wj[MAX_THREADS];
            for (int t = 0; t < nthreads; ++t) {
                wj[t].m = &m;
                wj[t].tid = tid;
                wj[t].beg = (m.slice_size * (int64_t)t) / (int64_t)nthreads;
                wj[t].end = (m.slice_size * (int64_t)(t + 1)) / (int64_t)nthreads;
                wj[t].shift = shift_est;
                wj[t].omega = omega;
                checked_pthread_create(&th[t], write_back_worker, &wj[t]);
            }
            for (int t = 0; t < nthreads; ++t) checked_pthread_join(th[t]);
        }

        float vmn, vmx;
        find_minmax_V(&m, nthreads, &vmn, &vmx);
        shift_est = 0.5f * (glo + ghi) + 0.25f * (vmn - 1.0f);

        if (sw <= 5 || sw % 5 == 0 || sw == sweeps || (ghi - glo) < 2e-5f) {
            printf("  VI sw=%3d | g_lo=%.7f g_hi=%.7f span=%.2e | V in [%.3f, %.3f] | %.2fs\n",
                   sw, glo, ghi, ghi - glo, vmn, vmx, wall_sec() - t0);
            fflush(stdout);
            if ((ghi - glo) < 2e-5f && sw >= 20) break;
        }
    }

    /* Shift V so min(V) == 0 and quantize to exact dyadic rationals */
    float vmn, vmx;
    find_minmax_V(&m, nthreads, &vmn, &vmx);
    {
        float q_scale = use_u16 ? m.u16_scale : 65536.0f;
        pthread_t th[MAX_THREADS];
        VecOpJob jobs[MAX_THREADS];
        for (int t = 0; t < nthreads; ++t) {
            memset(&jobs[t], 0, sizeof(VecOpJob));
            jobs[t].m = &m;
            jobs[t].beg = (m.total_states * (int64_t)t) / (int64_t)nthreads;
            jobs[t].end = (m.total_states * (int64_t)(t + 1)) / (int64_t)nthreads;
            jobs[t].mode = 1;
            jobs[t].shift_val = vmn;
            jobs[t].q_scale = q_scale;
            checked_pthread_create(&th[t], vec_op_worker, &jobs[t]);
        }
        for (int t = 0; t < nthreads; ++t) checked_pthread_join(th[t]);
    }

    if (!skip_cert) {
        pthread_t th[MAX_THREADS];
        CertFeJob jobs[MAX_THREADS];
        int step = (m.T + nthreads - 1) / nthreads;
        int launched = 0;
        for (int t = 0; t < nthreads; ++t) {
            int s = t * step, e = (t + 1) * step;
            if (s >= m.T) break;
            if (e > m.T) e = m.T;
            jobs[t].m = &m; jobs[t].tid_beg = s; jobs[t].tid_end = e;
            jobs[t].gmax = -1e300; jobs[t].gmin = 1e300; jobs[t].fe_ok = 0; jobs[t].nonfinite_err = 0;
            checked_pthread_create(&th[t], cert_fe_worker, &jobs[t]);
            launched++;
        }
        double gmax_cert = -1e300, gmin_cert = 1e300;
        int all_ok = 1;
        int nonfinite_any = 0;
        for (int t = 0; t < launched; ++t) {
            checked_pthread_join(th[t]);
            if (!jobs[t].fe_ok) all_ok = 0;
            if (jobs[t].nonfinite_err) nonfinite_any = 1;
            if (!isfinite(jobs[t].gmax) || !isfinite(jobs[t].gmin)) nonfinite_any = 1;
            if (jobs[t].gmax > gmax_cert) gmax_cert = jobs[t].gmax;
            if (jobs[t].gmin < gmin_cert) gmin_cert = jobs[t].gmin;
        }
        if (!all_ok || nonfinite_any || !isfinite(gmax_cert) || !isfinite(gmin_cert)) {
            fprintf(stderr, "Constructor FE_UPWARD residual check failed (fe_ok=%d, nonfinite=%d)\n",
                    all_ok, nonfinite_any);
            return 3;
        }
        printf("=============================================================\n");
        printf("CONSTRUCTOR CANDIDATE FE_UPWARD RESIDUAL (%.2fs; verify with c12a_table_audit + verify_c12a):\n", wall_sec() - t0);
        printf("  w=%d W=%.6f Ng=%d Ny=%d N=%lld (%s)\n",
               m.w, m.W, m.Ng, m.Ny, (long long)m.total_states, use_u16 ? "u16/4096" : "fp32/65536");
        printf("  candidate max_g = %.12f  (min_g = %.12f, span = %.3e)\n",
               gmax_cert, gmin_cert, gmax_cert - gmin_cert);
        printf("  V_shifted span = [0.000, %.4f]\n", vmx - vmn);
        printf("=============================================================\n");
        fflush(stdout);
    }

    if (strcmp(dump_prefix, "none") != 0) {
        char path[512];
        snprintf(path, sizeof(path), "%s.%s", dump_prefix, use_u16 ? "v16" : "vf32");
        FILE *fout = fopen(path, "wb");
        if (!fout) { perror("fopen dump"); return 1; }
        size_t chunk_elems = 64ULL * 1024 * 1024;
        if (use_u16) {
            for (int64_t off = 0; off < m.total_states; off += (int64_t)chunk_elems) {
                size_t cnt = (size_t)((m.total_states - off < (int64_t)chunk_elems)
                                      ? (m.total_states - off) : (int64_t)chunk_elems);
                if (fwrite(m.V_u16 + off, sizeof(uint16_t), cnt, fout) != cnt) {
                    fprintf(stderr, "Write error on %s\n", path);
                    fclose(fout);
                    return 1;
                }
            }
        } else {
            for (int64_t off = 0; off < m.total_states; off += (int64_t)chunk_elems) {
                size_t cnt = (size_t)((m.total_states - off < (int64_t)chunk_elems)
                                      ? (m.total_states - off) : (int64_t)chunk_elems);
                if (fwrite(m.V_f + off, sizeof(float), cnt, fout) != cnt) {
                    fprintf(stderr, "Write error on %s\n", path);
                    fclose(fout);
                    return 1;
                }
            }
        }
        fclose(fout);
        printf("Wrote witness to %s\n", path);
    }

    free(m.V_slice);
    free(m.V_u16);
    free(m.V_f);
    for (int span = 1; span < m.w; ++span) { free(m.dist_d[span]); free(m.dist_f[span]); }
    for (int tid = 0; tid < m.T; ++tid) { free(m.acts_by_tid[tid]); free(m.uniq_nt_by_tid[tid]); }
    return 0;
}
