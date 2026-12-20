#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint32_t MOD = 2130706433U;
static const uint32_t P_INV = 0x7EFFFFFFU;
static uint32_t R2 = 0;
static uint32_t ONE_M = 0;
static uint32_t TS_C0_M = 0;

static inline uint32_t mont_add(uint32_t a, uint32_t b) {
    uint32_t s = a + b;
    return s >= MOD ? s - MOD : s;
}

static inline uint32_t mont_sub(uint32_t a, uint32_t b) {
    return a >= b ? a - b : a + MOD - b;
}

static inline uint32_t mont_redc(uint64_t t) {
    uint32_t m = (uint32_t)t * P_INV;
    uint32_t r = (uint32_t)((t + (uint64_t)m * MOD) >> 32);
    return r >= MOD ? r - MOD : r;
}

static inline uint32_t mont_mul(uint32_t a, uint32_t b) {
    return mont_redc((uint64_t)a * b);
}

static inline uint32_t to_mont(uint32_t a) {
    return mont_mul(a % MOD, R2);
}

static inline uint32_t from_mont(uint32_t a) {
    return mont_redc((uint64_t)a);
}

static inline void inv_sbox_mont_x4(const uint32_t in[4], uint32_t out[4]) {
    uint32_t xAA[4], xAB[4], t[4];
    for (int k = 0; k < 4; k++) {
        uint32_t x = in[k];
        uint32_t x2 = mont_mul(x, x);
        uint32_t x4 = mont_mul(x2, x2);
        uint32_t x5 = mont_mul(x4, x);
        uint32_t x10 = mont_mul(x5, x5);
        uint32_t x20 = mont_mul(x10, x10);
        uint32_t x21 = mont_mul(x20, x);
        uint32_t x42 = mont_mul(x21, x21);
        uint32_t x84 = mont_mul(x42, x42);
        uint32_t x85 = mont_mul(x84, x);
        xAA[k] = mont_mul(x85, x85);
        xAB[k] = mont_mul(xAA[k], x);
        t[k] = x84;
    }
    for (int s = 0; s < 8; s++)
        for (int k = 0; k < 4; k++) t[k] = mont_mul(t[k], t[k]);
    for (int k = 0; k < 4; k++) t[k] = mont_mul(t[k], xAA[k]);
    for (int s = 0; s < 8; s++)
        for (int k = 0; k < 4; k++) t[k] = mont_mul(t[k], t[k]);
    for (int k = 0; k < 4; k++) t[k] = mont_mul(t[k], xAA[k]);
    for (int s = 0; s < 8; s++)
        for (int k = 0; k < 4; k++) t[k] = mont_mul(t[k], t[k]);
    for (int k = 0; k < 4; k++) out[k] = mont_mul(t[k], xAB[k]);
}

static int jacobi32(uint32_t a, uint32_t n) {
    a %= n;
    if (a == 0) return 0;
    int t = 1;
    while (a != 0) {
        int v = __builtin_ctz(a);
        a >>= v;
        if (v & 1) {
            uint32_t r = n & 7U;
            if (r == 3U || r == 5U) t = -t;
        }
        if ((a & 3U) == 3U && (n & 3U) == 3U) t = -t;
        uint32_t tmp = a;
        a = n % tmp;
        n = tmp;
    }
    return n == 1U ? t : 0;
}

static uint32_t mont_pow(uint32_t base_m, uint32_t exp) {
    uint32_t res = ONE_M;
    while (exp > 0) {
        if (exp & 1U) res = mont_mul(res, base_m);
        base_m = mont_mul(base_m, base_m);
        exp >>= 1;
    }
    return res;
}

static uint32_t sqrt_mod_p(uint32_t a) {
    a %= MOD;
    if (a == 0) return 0;
    uint32_t am = to_mont(a);
    uint32_t t = mont_pow(am, 127U);
    uint32_t r = mont_pow(am, 64U);
    uint32_t c = TS_C0_M;
    int m = 24;
    while (t != ONE_M) {
        uint32_t tt = t;
        int i = 0;
        while (tt != ONE_M && i < m) {
            tt = mont_mul(tt, tt);
            i++;
        }
        if (i >= m) return 0;
        uint32_t b = c;
        for (int j = 0; j < m - i - 1; j++) b = mont_mul(b, b);
        r = mont_mul(r, b);
        c = mont_mul(b, b);
        t = mont_mul(t, c);
        m = i;
    }
    return from_mont(r);
}

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void init_and_selftest(void) {
    uint64_t r2 = 1;
    for (int i = 0; i < 64; i++) r2 = (r2 * 2ULL) % MOD;
    R2 = (uint32_t)r2;
    ONE_M = to_mont(1U);

    if ((((uint64_t)MOD * P_INV) & 0xFFFFFFFFULL) != 0xFFFFFFFFULL) exit(1);

    uint32_t nr = 2U;
    while (jacobi32(nr, MOD) != -1) nr++;
    TS_C0_M = mont_pow(to_mont(nr), 127U);

    uint64_t rng = 0x123456789ABCDEF0ULL;
    for (int i = 0; i < 100; i++) {
        uint32_t a = (uint32_t)(splitmix64(&rng) % MOD);
        uint32_t b = (uint32_t)(splitmix64(&rng) % MOD);
        uint32_t got = from_mont(mont_mul(to_mont(a), to_mont(b)));
        if (got != (uint32_t)(((uint64_t)a * b) % MOD)) exit(1);
    }
    for (int i = 0; i < 25; i++) {
        uint32_t s1a[4], sinv[4];
        for (int k = 0; k < 4; k++) s1a[k] = to_mont((uint32_t)(splitmix64(&rng) % MOD));
        inv_sbox_mont_x4(s1a, sinv);
        for (int k = 0; k < 4; k++) {
            uint32_t cb = mont_mul(mont_mul(sinv[k], sinv[k]), sinv[k]);
            if (from_mont(cb) != from_mont(s1a[k])) exit(1);
            uint32_t s1 = from_mont(s1a[k]);
            uint32_t sinv1 = from_mont(sinv[k]);
            uint32_t c0 = 1U + (uint32_t)(splitmix64(&rng) % (MOD - 1U));
            uint32_t tplus = (uint32_t)(splitmix64(&rng) % MOD);
            uint32_t s2 = (uint32_t)((tplus + MOD - (uint64_t)c0 * ((sinv1 + MOD - s1) % MOD) % MOD) % MOD);
            uint32_t u_plus_t = to_mont((uint32_t)(((uint64_t)c0 * s1 + MOD - s2 + tplus) % MOD));
            uint32_t lhs3 = mont_mul(mont_mul(u_plus_t, u_plus_t), u_plus_t);
            uint32_t c0_m = to_mont(c0);
            uint32_t rhs = mont_mul(mont_mul(mont_mul(c0_m, c0_m), c0_m), s1a[k]);
            if (lhs3 != rhs) exit(1);
            uint32_t u_bad = mont_sub(u_plus_t, ONE_M);
            if (mont_mul(mont_mul(u_bad, u_bad), u_bad) == rhs) exit(1);
        }
    }
}

static uint32_t read_u32_mod(FILE *fp) {
    uint32_t v = 0;
    if (fscanf(fp, "%" SCNu32, &v) != 1) exit(1);
    return v % MOD;
}

static void solve_block_yabs(
    uint64_t blk, uint64_t seed_base, uint32_t ell, uint32_t free_cnt,
    const uint32_t b_vec[16], const uint32_t A[16][16], uint32_t y_abs[16]
) {
    uint64_t mix = blk;
    uint64_t rng = seed_base ^ splitmix64(&mix);
    uint32_t last = free_cnt - 1U;
    uint32_t z_free[16], sq[16];
    for (;;) {
        for (uint32_t i = 0; i < last; i++) {
            uint32_t y = 1U + (uint32_t)(splitmix64(&rng) % (MOD - 1U));
            y_abs[ell + i] = y;
            z_free[i] = (uint32_t)(((uint64_t)y * y) % MOD);
        }
        z_free[last] = 1U + (uint32_t)(splitmix64(&rng) % (MOD - 1U));

        int dead = 0;
        for (uint32_t j = 0; j < ell; j++) {
            uint64_t acc = b_vec[j];
            for (uint32_t i = 0; i < free_cnt; i++) acc = (acc + (uint64_t)A[j][i] * z_free[i]) % MOD;
            sq[j] = (uint32_t)acc;
            if (A[j][last] == 0U && jacobi32(sq[j], MOD) != 1) dead = 1;
        }
        if (dead && last > 0U) continue;

        int found = 0;
        uint32_t max_steps = (last > 0U) ? 2000000U : MOD;
        for (uint32_t step = 0; step < max_steps; step++) {
            if (jacobi32(z_free[last], MOD) == 1) {
                int ok = 1;
                for (uint32_t j = 0; j < ell; j++) {
                    if (jacobi32(sq[j], MOD) != 1) { ok = 0; break; }
                }
                if (ok) { found = 1; break; }
            }
            z_free[last] = mont_add(z_free[last], 1U);
            for (uint32_t j = 0; j < ell; j++) sq[j] = mont_add(sq[j], A[j][last]);
        }
        if (found) break;
        if (last == 0U) exit(1);
    }
    y_abs[15] = sqrt_mod_p(z_free[last]);
    for (uint32_t j = 0; j < ell; j++) y_abs[j] = sqrt_mod_p(sq[j]);
}

int main(int argc, char **argv) {
    const char *param_path = NULL;
    uint64_t start_block = 0, bench_blocks = 0;
    int self_test_only = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test-only") == 0) {
            self_test_only = 1;
        } else if (strcmp(argv[i], "--param") == 0 && i + 1 < argc) {
            param_path = argv[++i];
        } else if (strcmp(argv[i], "--start-block") == 0 && i + 1 < argc) {
            start_block = strtoull(argv[++i], NULL, 10);
        } else if (strcmp(argv[i], "--bench-compare") == 0 && i + 1 < argc) {
            bench_blocks = strtoull(argv[++i], NULL, 10);
        } else {
            return 1;
        }
    }

    init_and_selftest();
    if (self_test_only && !param_path) {
        printf("SELF-TEST OK\n");
        return 0;
    }
    if (!param_path || bench_blocks == 0 || bench_blocks > 10000ULL) return 1;

    FILE *fp = fopen(param_path, "r");
    if (!fp) return 1;

    uint32_t ell = 0, free_cnt = 0;
    uint64_t seed_base = 0;
    if (fscanf(fp, "%" SCNu32 " %" SCNu32 " %" SCNu64, &ell, &free_cnt, &seed_base) != 3) return 1;
    if (ell > 15U || free_cnt != 16U - ell) return 1;

    uint32_t m_inv_00 = read_u32_mod(fp);
    uint32_t tgt_plus = read_u32_mod(fp);
    uint32_t tgt_minus = read_u32_mod(fp);
    uint32_t c_last[16], inv1_row0[16], inv2_row0[16], b_vec[16], A[16][16];
    for (int i = 0; i < 16; i++) c_last[i] = read_u32_mod(fp);
    for (int i = 0; i < 16; i++) inv1_row0[i] = read_u32_mod(fp);
    for (int i = 0; i < 16; i++) inv2_row0[i] = read_u32_mod(fp);
    for (uint32_t j = 0; j < ell; j++) b_vec[j] = read_u32_mod(fp);
    for (uint32_t j = 0; j < ell; j++)
        for (uint32_t i = 0; i < free_cnt; i++) A[j][i] = read_u32_mod(fp);
    fclose(fp);

    uint32_t (*all_yabs)[16] = malloc((size_t)bench_blocks * sizeof(*all_yabs));
    if (!all_yabs) return 1;
    for (uint64_t b = 0; b < bench_blocks; b++) {
        solve_block_yabs(start_block + b, seed_base, ell, free_cnt, b_vec, A, all_yabs[b]);
    }

    uint32_t m_inv_00_m = to_mont(m_inv_00);
    uint32_t tgt_plus_m = to_mont(tgt_plus);
    uint32_t tgt_minus_m = to_mont(tgt_minus);

    uint64_t hits_39 = 0;
    double t0 = now_sec();
    for (uint64_t b = 0; b < bench_blocks; b++) {
        uint32_t *y_abs = all_yabs[b];
        uint32_t ds1[16], ds2[16], s1_0 = 0, s2_0 = 0;
        for (int i = 0; i < 16; i++) {
            uint32_t diff = mont_sub(y_abs[i], c_last[i]);
            uint32_t y2 = mont_add(y_abs[i], y_abs[i]);
            s1_0 = mont_add(s1_0, to_mont((uint32_t)(((uint64_t)inv1_row0[i] * diff) % MOD)));
            s2_0 = mont_add(s2_0, to_mont((uint32_t)(((uint64_t)inv2_row0[i] * diff) % MOD)));
            ds1[i] = to_mont((uint32_t)(((uint64_t)inv1_row0[i] * y2) % MOD));
            ds2[i] = to_mont((uint32_t)(((uint64_t)inv2_row0[i] * y2) % MOD));
        }
        uint32_t g_cur = 0;
        for (uint32_t m_hi = 0; m_hi < 16384U; m_hi++) {
            if (m_hi > 0U) {
                int bit = __builtin_ctz(m_hi);
                int lane = 2 + bit;
                g_cur ^= (1U << bit);
                if ((g_cur >> bit) & 1U) {
                    s1_0 = mont_sub(s1_0, ds1[lane]);
                    s2_0 = mont_sub(s2_0, ds2[lane]);
                } else {
                    s1_0 = mont_add(s1_0, ds1[lane]);
                    s2_0 = mont_add(s2_0, ds2[lane]);
                }
            }
            uint32_t s1[4], s2[4], inv_s1[4];
            s1[0] = s1_0; s2[0] = s2_0;
            s1[1] = mont_sub(s1_0, ds1[0]); s2[1] = mont_sub(s2_0, ds2[0]);
            s1[2] = mont_sub(s1_0, ds1[1]); s2[2] = mont_sub(s2_0, ds2[1]);
            s1[3] = mont_sub(s1[1], ds1[1]); s2[3] = mont_sub(s2[1], ds2[1]);
            inv_sbox_mont_x4(s1, inv_s1);
            for (int k = 0; k < 4; k++) {
                uint32_t val = mont_add(s2[k], mont_mul(m_inv_00_m, mont_sub(inv_s1[k], s1[k])));
                if (__builtin_expect(val == tgt_plus_m || val == tgt_minus_m, 0)) hits_39++;
            }
        }
    }
    double t1 = now_sec();

    uint32_t c0_3 = (uint32_t)((((uint64_t)m_inv_00 * m_inv_00) % MOD) * m_inv_00 % MOD);
    uint32_t K_u[16], K_r[16];
    uint64_t sum_ku_clast = 0, sum_kr_clast = 0;
    for (int i = 0; i < 16; i++) {
        K_u[i] = (uint32_t)(((uint64_t)m_inv_00 * inv1_row0[i] + MOD - inv2_row0[i]) % MOD);
        K_r[i] = (uint32_t)(((uint64_t)c0_3 * inv1_row0[i]) % MOD);
        sum_ku_clast = (sum_ku_clast + (uint64_t)K_u[i] * c_last[i]) % MOD;
        sum_kr_clast = (sum_kr_clast + (uint64_t)K_r[i] * c_last[i]) % MOD;
    }
    uint32_t u_const_m = to_mont((uint32_t)((tgt_plus + MOD - sum_ku_clast) % MOD));
    uint32_t r_const_m = to_mont((uint32_t)((MOD - sum_kr_clast) % MOD));
    uint32_t delta_t_m = mont_sub(to_mont(tgt_minus), to_mont(tgt_plus));

    uint64_t hits_4 = 0;
    double t2 = now_sec();
    for (uint64_t b = 0; b < bench_blocks; b++) {
        uint32_t *y_abs = all_yabs[b];
        uint32_t du[16], dr[16], up_0 = u_const_m, r_0 = r_const_m;
        for (int i = 0; i < 16; i++) {
            uint32_t ku_y = (uint32_t)(((uint64_t)K_u[i] * y_abs[i]) % MOD);
            uint32_t kr_y = (uint32_t)(((uint64_t)K_r[i] * y_abs[i]) % MOD);
            up_0 = mont_add(up_0, to_mont(ku_y));
            r_0 = mont_add(r_0, to_mont(kr_y));
            du[i] = to_mont(mont_add(ku_y, ku_y));
            dr[i] = to_mont(mont_add(kr_y, kr_y));
        }
        uint32_t g_cur = 0;
        for (uint32_t m_hi = 0; m_hi < 16384U; m_hi++) {
            if (m_hi > 0U) {
                int bit = __builtin_ctz(m_hi);
                int lane = 2 + bit;
                g_cur ^= (1U << bit);
                if ((g_cur >> bit) & 1U) {
                    up_0 = mont_sub(up_0, du[lane]);
                    r_0 = mont_sub(r_0, dr[lane]);
                } else {
                    up_0 = mont_add(up_0, du[lane]);
                    r_0 = mont_add(r_0, dr[lane]);
                }
            }
            uint32_t dp[4], rv[4], dm[4], dp2[4], dm2[4], dp3[4], dm3[4];
            dp[0] = up_0; rv[0] = r_0;
            dp[1] = mont_sub(up_0, du[0]); rv[1] = mont_sub(r_0, dr[0]);
            dp[2] = mont_sub(up_0, du[1]); rv[2] = mont_sub(r_0, dr[1]);
            dp[3] = mont_sub(dp[1], du[1]); rv[3] = mont_sub(rv[1], dr[1]);
            for (int k = 0; k < 4; k++) {
                dm[k] = mont_add(dp[k], delta_t_m);
                dp2[k] = mont_mul(dp[k], dp[k]);
                dm2[k] = mont_mul(dm[k], dm[k]);
                dp3[k] = mont_mul(dp2[k], dp[k]);
                dm3[k] = mont_mul(dm2[k], dm[k]);
            }
            for (int k = 0; k < 4; k++) {
                if (__builtin_expect(dp3[k] == rv[k] || dm3[k] == rv[k], 0)) hits_4++;
            }
        }
    }
    double t3 = now_sec();
    free(all_yabs);

    uint64_t cands = bench_blocks * 65536ULL;
    double dt_39 = t1 - t0;
    double dt_4 = t3 - t2;
    double mcps_39 = (double)cands / (dt_39 > 1e-9 ? dt_39 : 1e-9) / 1e6;
    double mcps_4 = (double)cands / (dt_4 > 1e-9 ? dt_4 : 1e-9) / 1e6;
    double ratio = (dt_4 > 1e-9) ? (dt_39 / dt_4) : 0.0;
    int match = (hits_39 == hits_4);

    printf("BENCH {\"blocks\": %" PRIu64 ", \"candidates\": %" PRIu64
           ", \"baseline_39mul_s\": %.6f, \"baseline_39mul_mcps\": %.3f"
           ", \"cubic_4mul_s\": %.6f, \"cubic_4mul_mcps\": %.3f"
           ", \"speedup_ratio\": %.3f, \"hits_39\": %" PRIu64 ", \"hits_4\": %" PRIu64
           ", \"hits_match\": %s}\n",
           bench_blocks, cands, dt_39, mcps_39, dt_4, mcps_4, ratio, hits_39, hits_4,
           match ? "true" : "false");
    return match ? 0 : 1;
}
