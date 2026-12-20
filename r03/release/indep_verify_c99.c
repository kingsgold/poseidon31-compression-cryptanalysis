#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MOD 2130706433U
#define ALPHA_INV 1420470955U
#define T 16
#define MAX_R 64U
#define SEED 0xC09DE4U

typedef struct { uint32_t v[T][T]; } Mat;
typedef struct { uint32_t v[MAX_R][T]; } RoundConsts;

static uint32_t add_mod(uint32_t a, uint32_t b) {
    return (uint32_t)(((uint64_t)a + (uint64_t)b) % MOD);
}

static uint32_t sub_mod(uint32_t a, uint32_t b) {
    return (uint32_t)(((uint64_t)a + MOD - ((uint64_t)b % MOD)) % MOD);
}

static uint32_t mul_mod(uint32_t a, uint32_t b) {
    return (uint32_t)(((uint64_t)a * (uint64_t)b) % MOD);
}

static uint32_t pow_mod(uint32_t base, uint32_t exp) {
    uint32_t res = 1U;
    base %= MOD;
    while (exp > 0U) {
        if (exp & 1U) res = mul_mod(res, base);
        base = mul_mod(base, base);
        exp >>= 1;
    }
    return res;
}

static uint32_t sbox3(uint32_t x) {
    return mul_mod(mul_mod(x, x), x);
}

static uint32_t inv_mod(uint32_t a) {
    return pow_mod(a, MOD - 2U);
}

static void build_cauchy_mds(Mat *M) {
    for (int i = 0; i < T; i++) {
        for (int j = 0; j < T; j++) {
            int64_t d = ((int64_t)i - 16 - (int64_t)j + 2LL * (int64_t)MOD) % (int64_t)MOD;
            M->v[i][j] = inv_mod((uint32_t)d);
        }
    }
}

static void build_plonky3_mds(Mat *M) {
    static const uint32_t FIRST_ROW[T] = {
        1, 1, 51, 1, 11, 17, 2, 1, 101, 63, 15, 2, 67, 22, 13, 3
    };
    for (int i = 0; i < T; i++) {
        for (int j = 0; j < T; j++) {
            M->v[i][j] = FIRST_ROW[(j - i + 16) % 16] % MOD;
        }
    }
}

static int check_mds(const Mat *M) {
    for (int i = 0; i < T; i++) {
        for (int j = 0; j < T; j++) {
            if (M->v[i][j] == 0U || M->v[i][j] >= MOD) return 0;
        }
    }
    for (int r1 = 0; r1 < T; r1++) {
        for (int r2 = r1 + 1; r2 < T; r2++) {
            for (int c1 = 0; c1 < T; c1++) {
                for (int c2 = c1 + 1; c2 < T; c2++) {
                    uint32_t det = sub_mod(
                        mul_mod(M->v[r1][c1], M->v[r2][c2]),
                        mul_mod(M->v[r1][c2], M->v[r2][c1])
                    );
                    if (det == 0U) return 0;
                }
            }
        }
    }
    return 1;
}

static void put_bits(uint8_t *dst, uint32_t val, int width) {
    for (int i = 0; i < width; i++) {
        dst[i] = (uint8_t)((val >> (width - 1 - i)) & 1U);
    }
}

static uint8_t clock_grain(uint8_t s[80]) {
    uint8_t nb = (uint8_t)(s[0] ^ s[13] ^ s[23] ^ s[38] ^ s[51] ^ s[62]);
    uint8_t old = s[0];
    for (int i = 0; i < 79; i++) s[i] = s[i + 1];
    s[79] = nb;
    return old;
}

static void init_grain_rc(uint32_t r_f, uint32_t r_p, RoundConsts *rc) {
    uint8_t s[80];
    s[0] = 1; s[1] = 0; s[2] = 0;
    put_bits(&s[3], 3U, 5);
    put_bits(&s[8], 31U, 10);
    put_bits(&s[18], 16U, 10);
    put_bits(&s[28], r_f, 10);
    put_bits(&s[38], r_p, 10);
    for (int i = 48; i < 80; i++) s[i] = 1;
    for (int i = 0; i < 160; i++) (void)clock_grain(s);
    uint32_t total_r = r_f + r_p;
    for (uint32_t r = 0; r < total_r; r++) {
        for (int i = 0; i < T; i++) {
            uint32_t val;
            do {
                val = 0U;
                for (int b = 0; b < 31; b++) {
                    val = (val << 1) | (uint32_t)clock_grain(s);
                }
            } while (val >= MOD);
            rc->v[r][i] = val;
        }
    }
}

static void poseidon_perm(
    uint32_t state[T], const Mat *M, const RoundConsts *rc,
    uint32_t r_f0, uint32_t r_p, uint32_t r_f1)
{
    uint32_t total = r_f0 + r_p + r_f1;
    for (uint32_t r = 0; r < total; r++) {
        for (int i = 0; i < T; i++) state[i] = add_mod(state[i], rc->v[r][i]);
        if (r < r_f0 || r >= r_f0 + r_p) {
            for (int i = 0; i < T; i++) state[i] = sbox3(state[i]);
        } else {
            state[0] = sbox3(state[0]);
        }
        uint32_t next[T];
        for (int i = 0; i < T; i++) {
            uint32_t acc = 0U;
            for (int j = 0; j < T; j++) {
                acc = add_mod(acc, mul_mod(M->v[i][j], state[j]));
            }
            next[i] = acc;
        }
        for (int i = 0; i < T; i++) state[i] = next[i];
    }
}

static void compression_hash(
    const uint32_t in[T], const Mat *M, const RoundConsts *rc,
    uint32_t r_f0, uint32_t r_p, uint32_t r_f1, uint32_t out_len, uint32_t *out)
{
    uint32_t st[T];
    for (int i = 0; i < T; i++) st[i] = in[i] % MOD;
    poseidon_perm(st, M, rc, r_f0, r_p, r_f1);
    for (uint32_t i = 0; i < out_len; i++) out[i] = add_mod(st[i], in[i]);
}

static int read_u64(FILE *fp, uint64_t *out) {
    char tok[64];
    if (fscanf(fp, "%63s", tok) != 1) return 0;
    if (tok[0] < '0' || tok[0] > '9') return 0;
    errno = 0;
    char *end = NULL;
    unsigned long long v = strtoull(tok, &end, 10);
    if (errno != 0 || !end || *end != '\0') return 0;
    *out = (uint64_t)v;
    return 1;
}

static int read_u32_range(FILE *fp, uint32_t lo, uint32_t hi, uint32_t *out) {
    uint64_t v = 0;
    if (!read_u64(fp, &v) || v < lo || v > hi) return 0;
    *out = (uint32_t)v;
    return 1;
}

static int verify_record(
    int is_col, const Mat *M, const RoundConsts *rc,
    uint32_t r_f0, uint32_t r_p, uint32_t r_f1,
    uint32_t out_len, uint32_t seeded, uint32_t len_x, uint32_t hx_len,
    const uint64_t *x, const uint64_t *y_or_tgt, const uint64_t *exp_hx)
{
    if (out_len < 1U || out_len > (uint32_t)T) return 0;
    if (seeded > 1U || len_x != (seeded ? 15U : 16U)) return 0;
    if (hx_len != 0U && hx_len != out_len) return 0;
    for (uint32_t i = 0; i < len_x; i++) if (x[i] >= MOD) return 0;
    uint32_t y_len = is_col ? len_x : out_len;
    for (uint32_t i = 0; i < y_len; i++) if (y_or_tgt[i] >= MOD) return 0;
    for (uint32_t i = 0; i < hx_len; i++) if (exp_hx[i] >= MOD) return 0;
    if (is_col) {
        int diff = 0;
        for (uint32_t i = 0; i < len_x; i++) if (x[i] != y_or_tgt[i]) diff = 1;
        if (!diff) return 0;
    }
    uint32_t in_x[T], hx[T];
    if (seeded) {
        in_x[0] = SEED;
        for (uint32_t i = 0; i < 15U; i++) in_x[i + 1U] = (uint32_t)x[i];
    } else {
        for (uint32_t i = 0; i < 16U; i++) in_x[i] = (uint32_t)x[i];
    }
    compression_hash(in_x, M, rc, r_f0, r_p, r_f1, out_len, hx);
    if (hx_len == out_len) {
        for (uint32_t i = 0; i < out_len; i++) {
            if (hx[i] != (uint32_t)exp_hx[i]) return 0;
        }
    }
    if (is_col) {
        uint32_t in_y[T], hy[T];
        if (seeded) {
            in_y[0] = SEED;
            for (uint32_t i = 0; i < 15U; i++) in_y[i + 1U] = (uint32_t)y_or_tgt[i];
        } else {
            for (uint32_t i = 0; i < 16U; i++) in_y[i] = (uint32_t)y_or_tgt[i];
        }
        compression_hash(in_y, M, rc, r_f0, r_p, r_f1, out_len, hy);
        for (uint32_t i = 0; i < out_len; i++) if (hx[i] != hy[i]) return 0;
    } else {
        for (uint32_t i = 0; i < out_len; i++) {
            if (hx[i] != (uint32_t)y_or_tgt[i]) return 0;
        }
    }
    return 1;
}

static int run_self_test(const char *vec_path, const Mat *cauchy, const Mat *plonky3) {
    if (!vec_path || !check_mds(cauchy) || !check_mds(plonky3)) return 0;
    if (((uint64_t)3U * ALPHA_INV) % (MOD - 1U) != 1ULL) return 0;
    if (pow_mod(sbox3(123456789U), ALPHA_INV) != 123456789U) return 0;

    RoundConsts rc_c = {{{0}}};
    init_grain_rc(8U, 20U, &rc_c);
    uint32_t st[T] = {0};
    poseidon_perm(st, cauchy, &rc_c, 4U, 20U, 4U);
    if (st[0] != 1393439926U) return 0;

    FILE *fp = fopen(vec_path, "r");
    if (!fp) return 0;
    uint32_t kb_exp[T];
    RoundConsts kb_rc = {{{0}}};
    uint64_t t3_x[15], t3_y[15], t3_bad[15];
    int ok = 1;
    for (int i = 0; i < T && ok; i++) ok = read_u32_range(fp, 0U, MOD - 1U, &kb_exp[i]);
    for (int r = 0; r < 28 && ok; r++) {
        for (int i = 0; i < T && ok; i++) {
            ok = read_u32_range(fp, 0U, MOD - 1U, &kb_rc.v[r][i]);
        }
    }
    for (int i = 0; i < 15 && ok; i++) {
        uint32_t tmp = 0;
        ok = read_u32_range(fp, 0U, MOD - 1U, &tmp);
        t3_x[i] = tmp;
    }
    for (int i = 0; i < 15 && ok; i++) {
        uint32_t tmp = 0;
        ok = read_u32_range(fp, 0U, MOD - 1U, &tmp);
        t3_y[i] = tmp;
    }
    char extra[16];
    if (fscanf(fp, "%15s", extra) != EOF) ok = 0;
    fclose(fp);
    if (!ok) return 0;

    for (int i = 0; i < T; i++) st[i] = (uint32_t)i;
    poseidon_perm(st, plonky3, &kb_rc, 4U, 20U, 4U);
    for (int i = 0; i < T; i++) if (st[i] != kb_exp[i]) return 0;

    if (!verify_record(1, cauchy, &rc_c, 4U, 20U, 4U, 3U, 1U, 15U, 0U, t3_x, t3_y, NULL)) return 0;
    if (verify_record(1, cauchy, &rc_c, 4U, 20U, 4U, 4U, 1U, 15U, 0U, t3_x, t3_y, NULL)) return 0;
    if (verify_record(1, cauchy, &rc_c, 4U, 20U, 4U, 3U, 1U, 15U, 0U, t3_x, t3_x, NULL)) return 0;
    memcpy(t3_bad, t3_x, sizeof(t3_x));
    t3_bad[0] = (t3_x[0] + 1ULL) % MOD;
    if (verify_record(1, cauchy, &rc_c, 4U, 20U, 4U, 3U, 1U, 15U, 0U, t3_bad, t3_y, NULL)) return 0;
    return 1;
}

static int run_manifest(
    const char *path, const Mat *cauchy, const Mat *plonky3,
    uint32_t *pos_ok_cnt, uint32_t *neg_rej_cnt, uint32_t *total_out)
{
    FILE *fp = fopen(path, "r");
    if (!fp) return 0;
    uint32_t total = 0;
    if (!read_u32_range(fp, 0U, 1000000U, &total)) { fclose(fp); return 0; }
    *total_out = total;
    for (uint32_t idx = 0; idx < total; idx++) {
        char type_s[32], mds_s[32];
        uint32_t r_f, r_f0, r_f1, r_p, out_len, seeded, len_x, hx_len;
        if (fscanf(fp, "%31s %31s", type_s, mds_s) != 2) { fclose(fp); return 0; }
        int is_col = (strcmp(type_s, "collision") == 0) ? 1 : (strcmp(type_s, "preimage") == 0 ? 0 : -1);
        const Mat *M = (strcmp(mds_s, "cauchy") == 0) ? cauchy : (strcmp(mds_s, "plonky3") == 0 ? plonky3 : NULL);
        if (is_col < 0 || !M) { fclose(fp); return 0; }
        if (!read_u32_range(fp, 0U, MAX_R, &r_f) ||
            !read_u32_range(fp, 0U, MAX_R, &r_f0) ||
            !read_u32_range(fp, 0U, MAX_R, &r_f1) ||
            !read_u32_range(fp, 0U, MAX_R, &r_p) ||
            !read_u32_range(fp, 1U, (uint32_t)T, &out_len) ||
            !read_u32_range(fp, 0U, 1U, &seeded) ||
            !read_u32_range(fp, 1U, (uint32_t)T, &len_x) ||
            !read_u32_range(fp, 0U, (uint32_t)T, &hx_len)) { fclose(fp); return 0; }
        if (r_f + r_p == 0U || r_f + r_p > MAX_R || r_f0 + r_f1 > r_f || r_f0 + r_p + r_f1 == 0U) {
            fclose(fp);
            return 0;
        }
        if (len_x != (seeded ? 15U : 16U) || (hx_len != 0U && hx_len != out_len)) {
            fclose(fp);
            return 0;
        }
        uint64_t x[T] = {0}, y_or_tgt[T] = {0}, exp_hx[T] = {0}, x_bad[T] = {0};
        uint32_t y_len = is_col ? len_x : out_len;
        for (uint32_t i = 0; i < len_x; i++) if (!read_u64(fp, &x[i])) { fclose(fp); return 0; }
        for (uint32_t i = 0; i < y_len; i++) if (!read_u64(fp, &y_or_tgt[i])) { fclose(fp); return 0; }
        for (uint32_t i = 0; i < hx_len; i++) if (!read_u64(fp, &exp_hx[i])) { fclose(fp); return 0; }
        RoundConsts rc = {{{0}}};
        init_grain_rc(r_f, r_p, &rc);
        if (verify_record(is_col, M, &rc, r_f0, r_p, r_f1, out_len, seeded, len_x, hx_len, x, y_or_tgt, exp_hx)) {
            (*pos_ok_cnt)++;
        }
        memcpy(x_bad, x, sizeof(x));
        x_bad[0] = (x[0] + 1ULL) % MOD;
        if (!verify_record(is_col, M, &rc, r_f0, r_p, r_f1, out_len, seeded, len_x, 0U, x_bad, y_or_tgt, NULL)) {
            (*neg_rej_cnt)++;
        }
    }
    char extra[16];
    int eof_ok = (fscanf(fp, "%15s", extra) == EOF);
    fclose(fp);
    return eof_ok;
}

int main(int argc, char **argv) {
    int do_self_test = 0, arg_ok = 1;
    const char *vec_path = NULL, *manifest_path = NULL;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            do_self_test = 1;
        } else if (strcmp(argv[i], "--vectors") == 0 && i + 1 < argc) {
            vec_path = argv[++i];
        } else if (strcmp(argv[i], "--verify-manifest") == 0 && i + 1 < argc) {
            manifest_path = argv[++i];
        } else {
            arg_ok = 0;
        }
    }
    if (!do_self_test && !manifest_path) arg_ok = 0;

    Mat cauchy, plonky3;
    build_cauchy_mds(&cauchy);
    build_plonky3_mds(&plonky3);
    int base_ok = check_mds(&cauchy) && check_mds(&plonky3);
    int self_ok = 0;
    if (arg_ok && (do_self_test || vec_path)) {
        self_ok = run_self_test(vec_path, &cauchy, &plonky3);
    }

    uint32_t pos_passed = 0U, neg_rejected = 0U, total = 0U;
    int manifest_ok = 1;
    if (arg_ok && manifest_path) {
        manifest_ok = run_manifest(manifest_path, &cauchy, &plonky3, &pos_passed, &neg_rejected, &total);
    }

    int all_passed = arg_ok && base_ok && manifest_ok &&
                     (!do_self_test || self_ok) &&
                     (!manifest_path || (pos_passed == total && neg_rejected == total));

    printf("{\"all_passed\": %s, \"self_test\": %s, \"positive_passed\": %u, \"negative_rejected\": %u, \"total\": %u}\n",
           all_passed ? "true" : "false",
           self_ok ? "true" : "false",
           (unsigned)pos_passed,
           (unsigned)neg_rejected,
           (unsigned)total);
    return all_passed ? 0 : 1;
}
