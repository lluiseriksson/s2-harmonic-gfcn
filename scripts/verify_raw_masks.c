#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

// Independent ZERO-SYMMETRY-TRUST verifier over ALL 2^25 subsets of D4-25!
// Reads: n, n_tris, tris, n_terms, (mask_S, coeff_S) [already expanded across all 8 D4 images!]
// Exhaustively enumerates every raw admissible mask m in [0, 2^n) containing no forbidden triple,
// evaluates p(m) = sum_{S subset m} coeff_S in exact int64, and outputs (total_raw_adm, max_p, argmax_m).

static int n, n_tris, n_terms;
static uint32_t adj_tri[32][64];
static int adj_cnt[32];
static uint32_t t_mask[4096];
static int64_t t_coeff[4096];
// Group terms by their highest set bit (for O(1) incremental evaluation during DFS!)
static uint32_t bucket_mask[32][512];
static int64_t bucket_coeff[32][512];
static int bucket_cnt[32];

static uint64_t raw_adm_cnt = 0;
static int64_t best_val = INT64_MIN;
static uint32_t best_mask = 0;

static void dfs(int idx, uint32_t mask, int64_t cur_val) {
    if (idx == n) {
        raw_adm_cnt++;
        if (cur_val > best_val) { best_val = cur_val; best_mask = mask; }
        return;
    }
    // Branch 0: idx not in mask
    dfs(idx + 1, mask, cur_val);
    // Check forbidden triples ending at idx
    for (int j = 0; j < adj_cnt[idx]; j++) {
        if ((mask & adj_tri[idx][j]) == adj_tri[idx][j]) return;
    }
    uint32_t nm = mask | (1U << idx);
    int64_t nv = cur_val;
    int bc = bucket_cnt[idx];
    for (int j = 0; j < bc; j++) {
        if ((nm & bucket_mask[idx][j]) == bucket_mask[idx][j]) nv += bucket_coeff[idx][j];
    }
    dfs(idx + 1, nm, nv);
}

int main(void) {
    if (scanf("%d %d", &n, &n_tris) != 2) return 1;
    for (int i = 0; i < n_tris; i++) {
        int a, b, c;
        if (scanf("%d %d %d", &a, &b, &c) != 3) return 1;
        if (a > b) { int t=a; a=b; b=t; }
        if (b > c) { int t=b; b=c; c=t; }
        if (a > b) { int t=a; a=b; b=t; }
        adj_tri[c][adj_cnt[c]++] = (1U << a) | (1U << b);
    }
    if (scanf("%d", &n_terms) != 1) return 1;
    for (int i = 0; i < n_terms; i++) {
        uint32_t m; long long c;
        if (scanf("%u %lld", &m, &c) != 2) return 1;
        int hb = 31 - __builtin_clz(m);
        int k = bucket_cnt[hb]++;
        bucket_mask[hb][k] = m;
        bucket_coeff[hb][k] = (int64_t)c;
    }
    dfs(0, 0, 0);
    printf("RAW_ADM=%llu MAX_P=%lld ARGMAX=%u\n",
           (unsigned long long)raw_adm_cnt, (long long)best_val, best_mask);
    return 0;
}
