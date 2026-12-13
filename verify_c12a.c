/*
 * Independent C11 CPU FE_UPWARD Verifier for C_12a (BHH Planar Euclidean TSP UB).
 *
 * Independently re-enumerates all linear-forest topologies and cycle-free actions,
 * verifies probability sums and vertical reflection symmetry, reloads the binary
 * potential witness from disk, and checks the Bellman inequality over all states
 * under hardware-directed IEEE-754 FE_UPWARD rounding (self-tested per thread),
 * with four built-in perturbation checks (--nc).
 *
 * Build with strict IEEE-754 rounding flags:
 *   gcc -O3 -std=c11 -fno-fast-math -ffp-contract=off -frounding-math \
 *       -Wall -Wextra -pthread verify_c12a.c -lm -o verify_c12a
 *
 * Usage:
 *   ./verify_c12a <tables.bin> <witness.(v16|vf32)> <use_u16> <g_claim> <threads> [sym_y] [--nc]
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
    int32_t atype, u, v, nt;
} Act;

typedef struct {
    int32_t w, Ng, Ny, T, skip_mask, allow_spur;
    double W;
    int32_t n_g, n_y, Ng_tail, Ny_tail, Ng_tail_div, Ny_tail_div;
    int32_t sym_y, Ny_half;
    int64_t slice_size, total_states;
    double pg[16], py[16], side[16];
    double pg_hi[16], py_hi[16];
    int32_t *trans_off;
    Act *acts;
    int32_t total_acts;
    double *dist[7];
    const float *V_f;
    const uint16_t *V_u16;
    int use_u16;
    double inv_u16_scale;
    double g_claim;
} Ctx;

typedef struct { int8_t s[8]; } Topo;

static int topo_eq(const Topo *a, const Topo *b, int w) {
    for (int i = 0; i < w; ++i) if (a->s[i] != b->s[i]) return 0;
    return 1;
}

static int topo_find_or_add(Topo *arr, int *n, const Topo *t, int w) {
    for (int i = 0; i < *n; ++i) if (topo_eq(&arr[i], t, w)) return i;
    if (*n >= 1024) return -1;
    arr[*n] = *t;
    return (*n)++;
}

static void apply_merge_c(int8_t *st, int a, int b) {
    int sa = st[a], sb = st[b];
    if (sa == 1) {
        if (sb == 0) st[b] = 1;
        else { int q = sb - 2; st[b] = -1; st[q] = 1; }
    } else {
        int p = sa - 2;
        if (sb == 0) { st[b] = 2 + p; st[p] = 2 + b; }
        else if (sb == 1) { st[b] = -1; st[p] = 1; }
        else { int q = sb - 2; st[b] = -1; st[p] = 2 + q; st[q] = 2 + p; }
    }
}

static int independent_topology_check(const Ctx *ctx, int *out_cyc_tid, int *out_cyc_v) {
    if (!ctx || ctx->T <= 0 || ctx->T > 1024 || ctx->total_acts < 0 || !ctx->trans_off || !ctx->acts) {
        return -8;
    }
    if (ctx->trans_off[0] != 0 || ctx->trans_off[ctx->T] != ctx->total_acts) {
        return -8;
    }
    for (int t = 0; t < ctx->T; ++t) {
        if (ctx->trans_off[t] < 0 || ctx->trans_off[t] > ctx->trans_off[t + 1] ||
            ctx->trans_off[t + 1] > ctx->total_acts) {
            return -8;
        }
    }

    Topo topos[1024];
    int n_topos = 0;
    Topo init;
    memset(&init, 0, sizeof(init));
    init.s[0] = 1;
    if (topo_find_or_add(topos, &n_topos, &init, ctx->w) < 0) return -8;
    if (out_cyc_tid) *out_cyc_tid = -1;
    if (out_cyc_v) *out_cyc_v = -1;
    int w = ctx->w;
    int total_a = 0;
    for (int idx = 0; idx < n_topos; ++idx) {
        if (idx >= ctx->T) return -7;
        Topo st = topos[idx];
        int s0 = st.s[0];
        int a0 = ctx->trans_off[idx], a1 = ctx->trans_off[idx + 1];
        int expected_cnt = 0;
        if (s0 == -1) {
            Topo sh; memset(&sh, 0, sizeof(sh));
            for (int i = 1; i < w; ++i) sh.s[i - 1] = (st.s[i] >= 2) ? (st.s[i] - 1) : st.s[i];
            int nt = topo_find_or_add(topos, &n_topos, &sh, w);
            if (nt < 0 || nt >= ctx->T) return -7;
            if (a0 + expected_cnt >= a1) return -6;
            Act a = ctx->acts[a0 + expected_cnt++];
            if (a.atype != 0 || a.nt != nt) return -1;
        } else if (s0 == 0) {
            Topo sh; memset(&sh, 0, sizeof(sh));
            for (int i = 1; i < w; ++i) sh.s[i - 1] = (st.s[i] >= 2) ? (st.s[i] - 1) : st.s[i];
            int nt_sh = topo_find_or_add(topos, &n_topos, &sh, w);
            if (nt_sh < 0 || nt_sh >= ctx->T) return -7;
            if (ctx->skip_mask != 0) {
                if (a0 + expected_cnt >= a1) return -6;
                Act a = ctx->acts[a0 + expected_cnt++];
                if (a.atype != 3 || a.nt != nt_sh) return -2;
            }
            if (ctx->allow_spur) {
                for (int u = 1; u < w; ++u) {
                    if (a0 + expected_cnt >= a1) return -6;
                    Act a = ctx->acts[a0 + expected_cnt++];
                    int exp_v = (st.s[u] != 0) ? 1 : 0;
                    if (a.atype != 4 || a.u != u || a.v != exp_v || a.nt != nt_sh) return -3;
                }
            }
            for (int u = 1; u < w; ++u) {
                if (st.s[u] == -1) continue;
                for (int v = u + 1; v < w; ++v) {
                    if (st.s[v] == -1) continue;
                    if (st.s[u] == 2 + v) continue;
                    int8_t nl[8]; memcpy(nl, st.s, 8);
                    int su = nl[u];
                    if (su == 0) { nl[0] = 2 + u; nl[u] = 2 + 0; }
                    else if (su == 1) { nl[0] = 1; nl[u] = -1; }
                    else { int p = su - 2; nl[u] = -1; nl[0] = 2 + p; nl[p] = 2 + 0; }
                    apply_merge_c(nl, 0, v);
                    Topo nsh; memset(&nsh, 0, sizeof(nsh));
                    for (int i = 1; i < w; ++i) nsh.s[i - 1] = (nl[i] >= 2) ? (nl[i] - 1) : nl[i];
                    int nt = topo_find_or_add(topos, &n_topos, &nsh, w);
                    if (nt < 0 || nt >= ctx->T) return -7;
                    if (a0 + expected_cnt >= a1) return -6;
                    Act a = ctx->acts[a0 + expected_cnt++];
                    if (a.atype != 2 || a.u != u || a.v != v || a.nt != nt) return -4;
                }
            }
        } else {
            for (int v = 1; v < w; ++v) {
                if (st.s[v] == -1) continue;
                if (s0 == 2 + v) {
                    if (out_cyc_tid && *out_cyc_tid < 0) { *out_cyc_tid = idx; *out_cyc_v = v; }
                    continue;
                }
                int8_t nl[8]; memcpy(nl, st.s, 8);
                apply_merge_c(nl, 0, v);
                Topo nsh; memset(&nsh, 0, sizeof(nsh));
                for (int i = 1; i < w; ++i) nsh.s[i - 1] = (nl[i] >= 2) ? (nl[i] - 1) : nl[i];
                int nt = topo_find_or_add(topos, &n_topos, &nsh, w);
                if (nt < 0 || nt >= ctx->T) return -7;
                if (a0 + expected_cnt >= a1) return -6;
                Act a = ctx->acts[a0 + expected_cnt++];
                if (a.atype != 1 || a.u != v || a.nt != nt) return -5;
            }
        }
        if (expected_cnt != (a1 - a0)) return -6;
        total_a += expected_cnt;
    }
    if (n_topos != ctx->T || total_a != ctx->total_acts) return -7;
    return 0;
}

typedef struct {
    const Ctx *ctx;
    int tid_start, tid_end;
    int64_t violations;
    int64_t neg_v_err;
    double max_g;
    double min_g;
    int stop_early;
    volatile int *stop_flag;
    int64_t tamper_idx;
    double tamper_delta;
    double dist_scale;
    int fe_ok;
} WorkerArg;

static inline double load_V(const Ctx *c, int64_t addr, int64_t tamper_idx, double tamper_delta) {
    double v = c->use_u16 ? ((double)c->V_u16[addr] * c->inv_u16_scale) : (double)c->V_f[addr];
    if (tamper_idx >= 0 && addr == tamper_idx) v += tamper_delta;
    return v;
}

static void *verify_worker(void *argp) {
    WorkerArg *wa = (WorkerArg *)argp;
    const Ctx *c = wa->ctx;
    volatile double one = 1.0, three = 3.0;
    fesetround(FE_UPWARD);   volatile double up = one / three;
    fesetround(FE_DOWNWARD); volatile double dn = one / three;
    wa->fe_ok = (up > dn);
    if (!wa->fe_ok) return NULL;
    fesetround(FE_UPWARD);

    int w = c->w, Ng = c->Ng, Ny = c->Ny, Ny_half = c->Ny_half, sym_y = c->sym_y, n_g = c->n_g, n_y = c->n_y;
    int NgNy = Ng * Ny_half;
    int64_t n_blocks = (int64_t)c->Ng_tail * c->Ny_tail;
    int64_t viol = 0, neg_v = 0;
    double gmax = -1e300, gmin = 1e300;
    double dsc = wa->dist_scale;

    double acc_arr[128];
    double ecost_fixed[128][6];
    int32_t gidx_last_base[16];
    double vnext_u[32];

    for (int tid = wa->tid_start; tid < wa->tid_end; ++tid) {
        if (wa->stop_early && __atomic_load_n(wa->stop_flag, __ATOMIC_RELAXED)) break;
        int a0 = c->trans_off[tid], a1 = c->trans_off[tid + 1];
        int n_acts = a1 - a0;
        const Act *acts = c->acts + a0;
        int32_t uniq_nt[32];
        int nt_loc[32];
        int n_uniq = 0;
        for (int ai = 0; ai < n_acts; ++ai) {
            int nt = acts[ai].nt;
            int pos = -1;
            for (int k = 0; k < n_uniq; ++k) if (uniq_nt[k] == nt) { pos = k; break; }
            if (pos < 0) { pos = n_uniq; uniq_nt[n_uniq++] = nt; }
            nt_loc[ai] = pos;
        }

        const double *d1 = c->dist[1], *d2 = c->dist[2], *d3 = c->dist[3], *d4 = c->dist[4], *d5 = c->dist[5], *d6 = c->dist[6];
        const double *d_last = (w == 5) ? d4 : ((w == 6) ? d5 : d6);

        for (int64_t b = 0; b < n_blocks; ++b) {
            if (wa->stop_early && (b & 255) == 0 && __atomic_load_n(wa->stop_flag, __ATOMIC_RELAXED)) goto done;
            int64_t g_tail = b / c->Ny_tail;
            int64_t y_tail = b % c->Ny_tail;
            int g_arr[6], y_arr[7];
            int tmp = (int)g_tail;
            for (int k = n_g - 2; k >= 0; --k) { g_arr[k] = tmp % Ng; tmp /= Ng; }
            tmp = (int)y_tail;
            for (int k = n_y - 2; k >= 0; --k) { y_arr[k] = tmp % Ny; tmp /= Ny; }

            int next_g1 = (int)(g_tail / c->Ng_tail_div);
            int next_gt_base = (int)(g_tail % c->Ng_tail_div) * Ng;
            int next_y0 = (int)(y_tail / c->Ny_tail_div);
            int next_yt_base = (int)(y_tail % c->Ny_tail_div) * Ny;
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
                ecost_fixed[xy][1] = d1[(gidx * Ny + y0) * Ny + y_arr[0]] * dsc;
                if (n_g >= 2) { gidx = gidx * Ng + g_arr[0]; ecost_fixed[xy][2] = d2[(gidx * Ny + y0) * Ny + y_arr[1]] * dsc; }
                if (n_g >= 3) { gidx = gidx * Ng + g_arr[1]; ecost_fixed[xy][3] = d3[(gidx * Ny + y0) * Ny + y_arr[2]] * dsc; }
                if (n_g >= 4) { gidx = gidx * Ng + g_arr[2]; ecost_fixed[xy][4] = d4[(gidx * Ny + y0) * Ny + y_arr[3]] * dsc; }
                if (n_g >= 5) { gidx = gidx * Ng + g_arr[3]; ecost_fixed[xy][5] = d5[(gidx * Ny + y0) * Ny + y_arr[4]] * dsc; }
                acc_arr[xy] = 0.0;
            }

            for (int gn = 0; gn < Ng; ++gn) {
                double pg = c->pg_hi[gn];
                int next_gt = next_gt_base + gn;
                for (int yn = 0; yn < Ny; ++yn) {
                    int next_yt = next_yt_base + yn;
                    int eff_next_yt = do_reflect ? (c->Ny_tail - 1 - next_yt) : next_yt;
                    int64_t next_local = (((int64_t)next_gt * c->Ny_tail + eff_next_yt) * Ng + next_g1) * Ny_half + eff_next_y0;
                    for (int ui = 0; ui < n_uniq; ++ui) {
                        int64_t addr = (int64_t)uniq_nt[ui] * c->slice_size + next_local;
                        vnext_u[ui] = load_V(c, addr, wa->tamper_idx, wa->tamper_delta);
                    }
                    double wt = pg * c->py_hi[yn];

                    for (int xy = 0; xy < NgNy; ++xy) {
                        int g1 = xy / Ny_half, y0 = xy % Ny_half;
                        int32_t gidx_last = gidx_last_base[g1] + gn;
                        double e_last = d_last[(gidx_last * Ny + y0) * Ny + yn] * dsc;

                        double best_q = 1e300;
                        for (int ai = 0; ai < n_acts; ++ai) {
                            Act a = acts[ai];
                            double vn = vnext_u[nt_loc[ai]];
                            double q;
                            if (a.atype == 0) {
                                q = vn;
                            } else if (a.atype == 3) {
                                if (!(c->skip_mask & (1 << y0))) continue;
                                q = c->side[y0] * dsc + vn;
                            } else if (a.atype == 4) {
                                int yu = (a.u < n_y) ? y_arr[a.u - 1] : yn;
                                if (a.v == 0 && (c->skip_mask & (1 << yu))) continue;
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

            int64_t base_addr = (int64_t)tid * c->slice_size + b * (int64_t)NgNy;
            for (int xy = 0; xy < NgNy; ++xy) {
                double vs = load_V(c, base_addr + xy, wa->tamper_idx, wa->tamper_delta);
                if (!isfinite(vs) || vs < 0.0) neg_v++;
                double gs = acc_arr[xy] - vs;
                if (!isfinite(gs) || !(gs <= c->g_claim)) viol++;
                if (gs > gmax) gmax = gs;
                if (gs < gmin) gmin = gs;
            }
            if (wa->stop_early && viol > 0) {
                __atomic_store_n(wa->stop_flag, 1, __ATOMIC_RELAXED);
                goto done;
            }
        }
    }
done:
    fesetround(FE_TONEAREST);
    wa->violations = viol;
    wa->neg_v_err = neg_v;
    wa->max_g = gmax;
    wa->min_g = gmin;
    return NULL;
}

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int run_pass(const Ctx *ctx, int n_threads, double g_claim, int stop_early,
                    int64_t tamper_idx, double tamper_delta, double dist_scale,
                    int64_t *out_viol, int64_t *out_neg, double *out_gmax, double *out_gmin) {
    Ctx c_local = *ctx;
    c_local.g_claim = g_claim;
    pthread_t th[MAX_THREADS];
    WorkerArg args[MAX_THREADS];
    volatile int stop_flag = 0;
    int step = (ctx->T + n_threads - 1) / n_threads;
    int launched = 0;
    for (int t = 0; t < n_threads; ++t) {
        int s = t * step, e = (t + 1) * step;
        if (s >= ctx->T) break;
        if (e > ctx->T) e = ctx->T;
        memset(&args[t], 0, sizeof(WorkerArg));
        args[t].ctx = &c_local;
        args[t].tid_start = s; args[t].tid_end = e;
        args[t].max_g = -1e300; args[t].min_g = 1e300;
        args[t].stop_early = stop_early; args[t].stop_flag = &stop_flag;
        args[t].tamper_idx = tamper_idx; args[t].tamper_delta = tamper_delta;
        args[t].dist_scale = dist_scale;
        int rc = pthread_create(&th[t], NULL, verify_worker, &args[t]);
        if (rc != 0) {
            fprintf(stderr, "FATAL: pthread_create failed for thread %d (rc=%d)\n", t, rc);
            exit(1);
        }
        launched++;
    }
    int64_t viol = 0, neg = 0;
    double gmx = -1e300, gmn = 1e300;
    int all_ok = 1;
    for (int t = 0; t < launched; ++t) {
        int rc = pthread_join(th[t], NULL);
        if (rc != 0) {
            fprintf(stderr, "FATAL: pthread_join failed for thread %d (rc=%d)\n", t, rc);
            exit(1);
        }
        if (!args[t].fe_ok) all_ok = 0;
        viol += args[t].violations;
        neg += args[t].neg_v_err;
        if (args[t].max_g > gmx) gmx = args[t].max_g;
        if (args[t].min_g < gmn) gmn = args[t].min_g;
    }
    *out_viol = viol; *out_neg = neg; *out_gmax = gmx; *out_gmin = gmn;
    return all_ok;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s tables.bin witness.(vf32|v16) use_u16 g_claim threads [sym_y] [--nc]\n", argv[0]);
        return 1;
    }
    const char *tab_path = argv[1];
    const char *wit_path = argv[2];
    int use_u16 = atoi(argv[3]);
    /* Round decimal g_claim downward so gs <= g_claim_dn strictly implies gs <= g_claim_exact */
    char *g_end = NULL;
    fesetround(FE_DOWNWARD);
    double g_claim = strtod(argv[4], &g_end);
    fesetround(FE_TONEAREST);
    if (!g_end || *g_end != '\0' || !isfinite(g_claim) || g_claim <= 0.0) {
        fprintf(stderr, "Invalid g_claim: %s\n", argv[4]);
        return 1;
    }
    int n_threads = atoi(argv[5]);
    if (n_threads < 1) n_threads = 1;
    if (n_threads > MAX_THREADS) n_threads = MAX_THREADS;
    int req_sym_y = 0, run_nc = 0;
    for (int i = 6; i < argc; ++i) {
        if (strcmp(argv[i], "--nc") == 0) run_nc = 1;
        else req_sym_y = atoi(argv[i]);
    }

    double t0 = wall_sec();
    Ctx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.use_u16 = use_u16;
    ctx.inv_u16_scale = 1.0 / 4096.0;
    ctx.g_claim = g_claim;

    FILE *fp = fopen(tab_path, "rb");
    if (!fp) { perror("fopen tables"); return 1; }
    char magic[4];
    if (fread(magic, 1, 4, fp) != 4 || memcmp(magic, "C12A", 4) != 0) {
        fprintf(stderr, "Invalid table magic\n");
        return 1;
    }
    if (fread(&ctx.w, 4, 1, fp) != 1 || fread(&ctx.Ng, 4, 1, fp) != 1 || fread(&ctx.Ny, 4, 1, fp) != 1 ||
        fread(&ctx.T, 4, 1, fp) != 1 || fread(&ctx.skip_mask, 4, 1, fp) != 1 ||
        fread(&ctx.allow_spur, 4, 1, fp) != 1 || fread(&ctx.W, 8, 1, fp) != 1) return 1;
    if (ctx.w < 4 || ctx.w > 7 || ctx.Ng < 2 || ctx.Ng > 15 || ctx.Ny < 3 || ctx.Ny > 15 || ctx.T < 1) {
        fprintf(stderr, "Invalid table header dimensions: w=%d Ng=%d Ny=%d T=%d\n", ctx.w, ctx.Ng, ctx.Ny, ctx.T);
        return 2;
    }
    int32_t outer_skip_mask = (1 << 0) | (1 << (ctx.Ny - 1));
    if (ctx.skip_mask != 0 && ctx.skip_mask != outer_skip_mask) {
        fprintf(stderr, "Error: invalid skip_mask=0x%x (only 0x0 or outer-bin mask 0x%x permitted)\n",
                ctx.skip_mask, outer_skip_mask);
        return 2;
    }

    ctx.inv_u16_scale = (ctx.w >= 7) ? (1.0 / 2048.0) : (1.0 / 4096.0);
    ctx.n_g = ctx.w - 2; ctx.n_y = ctx.w - 1;
    ctx.Ng_tail = 1; for (int i = 0; i < ctx.n_g - 1; ++i) ctx.Ng_tail *= ctx.Ng;
    ctx.Ny_tail = 1; for (int i = 0; i < ctx.n_y - 1; ++i) ctx.Ny_tail *= ctx.Ny;
    ctx.Ng_tail_div = ctx.Ng_tail / ctx.Ng;
    ctx.Ny_tail_div = ctx.Ny_tail / ctx.Ny;
    ctx.sym_y = req_sym_y;
    ctx.Ny_half = ctx.sym_y ? ((ctx.Ny + 1) / 2) : ctx.Ny;
    ctx.slice_size = (int64_t)ctx.Ng_tail * ctx.Ng * ctx.Ny_tail * ctx.Ny_half;
    ctx.total_states = (int64_t)ctx.T * ctx.slice_size;

    if (fread(ctx.pg, 8, (size_t)ctx.Ng, fp) != (size_t)ctx.Ng) return 1;
    if (fread(ctx.py, 8, (size_t)ctx.Ny, fp) != (size_t)ctx.Ny) return 1;
    if (fread(ctx.side, 8, (size_t)ctx.Ny, fp) != (size_t)ctx.Ny) return 1;
    if (ctx.sym_y) {
        for (int y = 0; y < ctx.Ny; ++y) {
            int ry = ctx.Ny - 1 - y;
            if (fabs(ctx.py[y] - ctx.py[ry]) > 1e-12 || fabs(ctx.side[y] - ctx.side[ry]) > 1e-11 ||
                (((ctx.skip_mask >> y) & 1) != ((ctx.skip_mask >> ry) & 1))) {
                fprintf(stderr, "Error: sym_y=1 requested on asymmetric table\n");
                return 2;
            }
        }
    }
    fesetround(FE_UPWARD);
    for (int i = 0; i < ctx.Ng; ++i) ctx.pg_hi[i] = ctx.pg[i] + 1e-14;
    for (int i = 0; i < ctx.Ny; ++i) ctx.py_hi[i] = ctx.py[i] + 1e-14;
    fesetround(FE_TONEAREST);

    if (ctx.T <= 0 || ctx.T > 1024) {
        fprintf(stderr, "Error: invalid T=%d in table\n", ctx.T);
        fclose(fp);
        return 2;
    }
    ctx.trans_off = (int32_t *)malloc((size_t)(ctx.T + 1) * sizeof(int32_t));
    if (!ctx.trans_off || fread(ctx.trans_off, 4, (size_t)(ctx.T + 1), fp) != (size_t)(ctx.T + 1)) return 1;
    if (fread(&ctx.total_acts, 4, 1, fp) != 1 || ctx.total_acts < 0 || ctx.total_acts > 1000000) return 1;
    ctx.acts = (Act *)malloc((size_t)(ctx.total_acts > 0 ? ctx.total_acts : 1) * sizeof(Act));
    if (!ctx.acts || fread(ctx.acts, sizeof(Act), (size_t)ctx.total_acts, fp) != (size_t)ctx.total_acts) return 1;

    int64_t gpow = 1;
    for (int span = 1; span < ctx.w; ++span) {
        gpow *= ctx.Ng;
        int64_t cnt = gpow * ctx.Ny * ctx.Ny;
        ctx.dist[span] = (double *)malloc((size_t)cnt * sizeof(double));
        if (fread(ctx.dist[span], 8, (size_t)cnt, fp) != (size_t)cnt) return 1;
        if (ctx.sym_y) {
            for (int64_t g = 0; g < gpow; ++g)
                for (int y1 = 0; y1 < ctx.Ny; ++y1)
                    for (int y2 = 0; y2 < ctx.Ny; ++y2)
                        if (fabs(ctx.dist[span][(g * ctx.Ny + y1) * ctx.Ny + y2] -
                                 ctx.dist[span][(g * ctx.Ny + (ctx.Ny - 1 - y1)) * ctx.Ny + (ctx.Ny - 1 - y2)]) > 1e-11) {
                            fprintf(stderr, "Error: sym_y=1 requested on asymmetric dist table\n");
                            return 2;
                        }
        }
    }
    fclose(fp);

    printf("=== Independent C11 CPU FE_UPWARD Verifier for C_12a ===\n");
    printf("  w=%d W=%.6f Ng=%d Ny=%d (Ny_half=%d sym_y=%d) T=%d skip_mask=0x%x spur=%d N=%lld mode=%s g_claim=%.10f threads=%d\n",
           ctx.w, ctx.W, ctx.Ng, ctx.Ny, ctx.Ny_half, ctx.sym_y, ctx.T, ctx.skip_mask, ctx.allow_spur,
           (long long)ctx.total_states, use_u16 ? "u16/4096" : "fp32", g_claim, n_threads);
    fflush(stdout);

    int cyc_tid = -1, cyc_v = -1;
    int topo_rc = independent_topology_check(&ctx, &cyc_tid, &cyc_v);
    if (topo_rc != 0) { printf("[1] Topology check FAILED rc=%d\n", topo_rc); return 2; }
    printf("[1] Independent C11 linear-forest topology & cycle-free check (T=%d, acts=%d): PASS\n",
           ctx.T, ctx.total_acts);

    double spg = 0, spy = 0;
    for (int i = 0; i < ctx.Ng; ++i) spg += ctx.pg[i];
    for (int i = 0; i < ctx.Ny; ++i) spy += ctx.py[i];
    if (fabs(spg - 1.0) > 1e-12 || fabs(spy - 1.0) > 1e-12) {
        printf("Probability sum mismatch\n");
        return 3;
    }

    double tl = wall_sec();
    FILE *fw = fopen(wit_path, "rb");
    if (!fw) { perror("fopen witness"); return 1; }
    size_t elem_sz = use_u16 ? sizeof(uint16_t) : sizeof(float);
    void *buf = malloc((size_t)ctx.total_states * elem_sz);
    if (!buf) { fprintf(stderr, "OOM allocating witness\n"); return 1; }
    size_t nr = fread(buf, elem_sz, (size_t)ctx.total_states, fw);
    fclose(fw);
    if ((int64_t)nr != ctx.total_states) {
        fprintf(stderr, "Short witness read %zu vs %lld\n", nr, (long long)ctx.total_states);
        return 1;
    }
    if (use_u16) ctx.V_u16 = (const uint16_t *)buf; else ctx.V_f = (const float *)buf;
    printf("[2] Loaded witness (%.2f GB) in %.2fs\n",
           (double)ctx.total_states * (double)elem_sz / 1e9, wall_sec() - tl);
    fflush(stdout);

    double tv = wall_sec();
    int64_t viol = 0, neg = 0;
    double gmax = 0, gmin = 0;
    int fe_ok = run_pass(&ctx, n_threads, g_claim, 0, -1, 0.0, 1.0, &viol, &neg, &gmax, &gmin);
    printf("[3] FULL FE_UPWARD VERIFY (%.2fs): %s\n",
           wall_sec() - tv, (fe_ok && viol == 0 && neg == 0) ? "PASS" : "FAIL");
    printf("    neg_v_err=%lld viol=%lld | certified FE_UPWARD max_g=%.12f <= claim=%.12f (diagnostic min_g=%.12f)\n",
           (long long)neg, (long long)viol, gmax, g_claim, gmin);
    fflush(stdout);
    if (!fe_ok || viol != 0 || neg != 0) return 4;

    if (run_nc) {
        printf("=== Perturbation Rejection Checks ===\n");
        int nc_pass = 0;
        int64_t v1, n1; double mx1, mn1;

        run_pass(&ctx, n_threads, gmax - 0.0002, 1, -1, 0.0, 1.0, &v1, &n1, &mx1, &mn1);
        printf("  [NC1: Lower claim by -2e-4] viol=%lld -> %s\n", (long long)v1, v1 > 0 ? "REJECTED (PASS)" : "FAIL");
        if (v1 > 0) nc_pass++;

        run_pass(&ctx, n_threads, g_claim, 1, 0, 0.5, 1.0, &v1, &n1, &mx1, &mn1);
        if (v1 == 0) run_pass(&ctx, n_threads, g_claim, 1, 100, -0.5, 1.0, &v1, &n1, &mx1, &mn1);
        printf("  [NC2: Perturb single V entry +-0.5] viol=%lld -> %s\n", (long long)v1, v1 > 0 ? "REJECTED (PASS)" : "FAIL");
        if (v1 > 0) nc_pass++;

        run_pass(&ctx, n_threads, g_claim, 1, -1, 0.0, 1.01, &v1, &n1, &mx1, &mn1);
        printf("  [NC3: Edge cost +1%% perturbation] viol=%lld -> %s\n", (long long)v1, v1 > 0 ? "REJECTED (PASS)" : "FAIL");
        if (v1 > 0) nc_pass++;

        /* NC4: Corrupt transition table by injecting a cycle-closing action and run ordinary topology checker */
        int rc4 = 0;
        if (cyc_tid >= 0 && cyc_v > 0) {
            Ctx bad = ctx;
            bad.total_acts = ctx.total_acts + 1;
            bad.trans_off = (int32_t *)malloc((size_t)(ctx.T + 1) * sizeof(int32_t));
            bad.acts = (Act *)malloc((size_t)bad.total_acts * sizeof(Act));
            int ins = ctx.trans_off[cyc_tid];
            for (int t = 0; t <= ctx.T; ++t)
                bad.trans_off[t] = (t <= cyc_tid) ? ctx.trans_off[t] : (ctx.trans_off[t] + 1);
            memcpy(bad.acts, ctx.acts, (size_t)ins * sizeof(Act));
            bad.acts[ins].atype = 1; bad.acts[ins].u = cyc_v; bad.acts[ins].v = 0; bad.acts[ins].nt = 0;
            memcpy(bad.acts + ins + 1, ctx.acts + ins, (size_t)(ctx.total_acts - ins) * sizeof(Act));
            rc4 = independent_topology_check(&bad, NULL, NULL);
            free(bad.trans_off);
            free(bad.acts);
        }
        printf("  [NC4: Inject cycle-closing action into transition table (tid=%d, u=%d)] rc=%d -> %s\n",
               cyc_tid, cyc_v, rc4, rc4 != 0 ? "REJECTED (PASS)" : "FAIL");
        if (rc4 != 0) nc_pass++;

        /* NC5: Malformed serialized row-offset table (out-of-bounds terminal / non-monotonic) rejected before acts[] indexing */
        int rc5a = 0, rc5b = 0;
        {
            Ctx bad = ctx;
            bad.trans_off = (int32_t *)malloc((size_t)(ctx.T + 1) * sizeof(int32_t));
            if (bad.trans_off) {
                memcpy(bad.trans_off, ctx.trans_off, (size_t)(ctx.T + 1) * sizeof(int32_t));
                bad.trans_off[ctx.T] = ctx.total_acts + 1;
                rc5a = independent_topology_check(&bad, NULL, NULL);
                memcpy(bad.trans_off, ctx.trans_off, (size_t)(ctx.T + 1) * sizeof(int32_t));
                if (ctx.T >= 2) bad.trans_off[1] = bad.trans_off[2] + 1;
                else bad.trans_off[0] = 1;
                rc5b = independent_topology_check(&bad, NULL, NULL);
                free(bad.trans_off);
            }
        }
        printf("  [NC5: Malformed trans_off table (oob/non-monotonic)] rc=(%d,%d) -> %s\n",
               rc5a, rc5b, (rc5a == -8 && rc5b == -8) ? "REJECTED (PASS)" : "FAIL");
        if (rc5a == -8 && rc5b == -8) nc_pass++;

        printf("VERIFICATION AND %d/5 PERTURBATION CHECKS PASSED (total %.2fs)\n", nc_pass, wall_sec() - t0);
        if (nc_pass != 5) return 5;
    }

    free(buf);
    free(ctx.trans_off);
    free(ctx.acts);
    for (int span = 1; span < ctx.w; ++span) free(ctx.dist[span]);
    return 0;
}
