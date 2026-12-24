/* Exact rectangle-cover bilinear speedup for sums.c (100% bit-for-bit identical output!).
 * Uses distributivity: sum_{(a,b) in R x C} (p[a] * p[b]) = (sum_{a in R} p[a]) * (sum_{b in C} p[b]).
 * Every subset sum is <= density[x] < 2^29, so 2 * subset_sum fits in u32 with zero overflow. */
#include "tables.h"

#define MAX_S 110
#define SUMS (2 * MAX_S + 1)
#define MAX_Z_PER_X 64
#define MAX_RECTS 256

typedef struct { int count; int of[LABELS][MESSAGES][MESSAGES]; } Types;

typedef struct {
    u32 rmask, cmask;
    u32 mult;
    int t_of[MID_LABELS]; /* target type for each active l index */
} Rect;

typedef struct {
    int n_active;
    int active_l[MID_LABELS];
    int n_rects;
    Rect rects[MAX_RECTS];
} Plan;

static u32 density[POINTS];
static u32 p[SUMS][MESSAGES][POINTS];
static u64 inner[PAIRS][SUMS][MAX_TYPES];
static u64 outer[POINTS][POINTS][2];
static u64 last[POINTS][POINTS][MAX_TYPES];

static int nz_for_x[POINTS];
static int z_for_x[POINTS][MAX_Z_PER_X];
static u64 w_for_x[POINTS][MAX_Z_PER_X];
static Plan round_plan[SUMS];

static void build_z_lookup(void) {
    for (int z = 0; z < PAIRS; z++) {
        for (int i = 0; i < BAND; i++) {
            int x = first[z] + i + MAX_X;
            if (x < 0 || x >= POINTS) continue;
            int k = nz_for_x[x]++;
            assert(k < MAX_Z_PER_X);
            z_for_x[x][k] = z;
            w_for_x[x][k] = noise[z][i];
        }
    }
}

static void read_types(Types *types) {
    types->count = read_index(MAX_TYPES + 1);
    for (int l = 0; l < LABELS; l++)
        for (int a = 0; a < MESSAGES; a++)
            for (int b = 0; b < MESSAGES; b++)
                types->of[l][a][b] = read_index(types->count);
}

static void build_plan_for_s(int s, const Types *types, Plan *pl) {
    const u64 *lambda = label[s - MAX_S + 3 * MAX_X];
    pl->n_active = 0;
    for (int l = 1; l <= MID_LABELS; l++)
        if (lambda[l] >= (1ULL << 30)) pl->active_l[pl->n_active++] = l;
    pl->n_rects = 0;
    if (pl->n_active == 0) return;

    /* Assign each (a, b) a signature ID based on types->of[active_l[al]][a][b]. */
    int sig_id[MESSAGES][MESSAGES];
    int sig_vals[MESSAGES * MESSAGES][MID_LABELS];
    int n_sigs = 0;
    for (int a = 0; a < MESSAGES; a++) {
        for (int b = 0; b < MESSAGES; b++) {
            int found = -1;
            for (int id = 0; id < n_sigs; id++) {
                int eq = 1;
                for (int al = 0; al < pl->n_active; al++)
                    if (sig_vals[id][al] != types->of[pl->active_l[al]][a][b]) { eq = 0; break; }
                if (eq) { found = id; break; }
            }
            if (found < 0) {
                found = n_sigs++;
                for (int al = 0; al < pl->n_active; al++)
                    sig_vals[found][al] = types->of[pl->active_l[al]][a][b];
            }
            sig_id[a][b] = found;
        }
    }
    /* For each signature, partition its cells into disjoint rectangles by grouping rows with equal colmask. */
    u32 covered[MESSAGES] = {0};
    for (int id = 0; id < n_sigs; id++) {
        u32 colmask[MESSAGES] = {0};
        for (int a = 0; a < MESSAGES; a++)
            for (int b = 0; b < MESSAGES; b++)
                if (sig_id[a][b] == id) colmask[a] |= (1U << b);
        int used_row[MESSAGES] = {0};
        for (int a = 0; a < MESSAGES; a++) {
            if (!colmask[a] || used_row[a]) continue;
            u32 cm = colmask[a], rm = 0;
            for (int a2 = a; a2 < MESSAGES; a2++)
                if (colmask[a2] == cm) { rm |= (1U << a2); used_row[a2] = 1; }
            /* Check if symmetric partner (cm, rm) was already emitted (merge with mult=2)! */
            int merged = 0;
            for (int r = 0; r < pl->n_rects; r++) {
                if (pl->rects[r].rmask == cm && pl->rects[r].cmask == rm) {
                    /* Verify same signature */
                    int same = 1;
                    for (int al = 0; al < pl->n_active; al++)
                        if (pl->rects[r].t_of[al] != sig_vals[id][al]) same = 0;
                    if (same && pl->rects[r].mult == 1 && rm != cm) {
                        pl->rects[r].mult = 2;
                        merged = 1;
                        break;
                    }
                }
            }
            if (!merged) {
                assert(pl->n_rects < MAX_RECTS);
                Rect *rc = &pl->rects[pl->n_rects++];
                rc->rmask = rm;
                rc->cmask = cm;
                rc->mult = 1;
                for (int al = 0; al < pl->n_active; al++) rc->t_of[al] = sig_vals[id][al];
            }
            for (int i = 0; i < MESSAGES; i++) if (rm & (1U << i)) {
                assert((covered[i] & cm) == 0);
                covered[i] |= cm;
            }
        }
    }
    /* Verify every (a, b) pair is covered exactly once! */
    u32 all_m = (1U << MESSAGES) - 1U;
    for (int a = 0; a < MESSAGES; a++) assert(covered[a] == all_m);
}

static void compute_outer(void) {
    u64 convolution[PAIRS] = {0};
    for (int x = 0; x < POINTS; x++)
        add_multiple(convolution + x, density[x], density, 0, POINTS - 1);
    for (int z = 0; z < PAIRS; z++)
        for (int i = 0; i < BAND; i++) {
            int x = first[z] + i + MAX_X;
            if (x < 0 || x >= POINTS) continue;
            u64 weight = times(convolution[z], noise[z][i]);
            for (int y = 0; y < POINTS; y++) {
                outer[x][y][0] += times(weight, label[z + y][0]);
                outer[x][y][1] += times(weight, label[z + y][LABELS - 1]);
            }
        }
}

static void compute_inner_plan(int s, int n_types, const Plan *pl) {
    const u64 *lambda = label[s - MAX_S + 3 * MAX_X];
    int z_from = s - MAX_S + MAX_X;
    int z_to = z_from + 2 * MAX_X;
    if (pl->n_active == 0) {
        for (int i = 0; i < POINTS; i++)
            memset(inner[z_from + i][s], 0, (size_t)n_types * sizeof(u64));
        return;
    }
    u64 by_type[MID_LABELS][MAX_TYPES][POINTS];
    for (int al = 0; al < pl->n_active; al++)
        for (int t = 0; t < n_types; t++)
            memset(by_type[al][t], 0, POINTS * sizeof(u64));

    for (int r = 0; r < pl->n_rects; r++) {
        const Rect *rc = &pl->rects[r];
        u32 pa[POINTS], pb[POINTS];
        int first_a = 1;
        for (int a = 0; a < MESSAGES; a++) if (rc->rmask & (1U << a)) {
            if (first_a) { memcpy(pa, p[s][a], sizeof pa); first_a = 0; }
            else for (int x = 0; x < POINTS; x++) pa[x] += p[s][a][x];
        }
        int lo_a = 0, hi_a = POINTS - 1;
        while (lo_a <= hi_a && !pa[lo_a]) lo_a++;
        while (lo_a <= hi_a && !pa[hi_a]) hi_a--;
        if (lo_a > hi_a) continue;

        const u32 *pb_ptr;
        int lo_b, hi_b;
        if (rc->cmask == rc->rmask) {
            pb_ptr = pa; lo_b = lo_a; hi_b = hi_a;
        } else {
            int first_b = 1;
            for (int b = 0; b < MESSAGES; b++) if (rc->cmask & (1U << b)) {
                if (first_b) { memcpy(pb, p[s][b], sizeof pb); first_b = 0; }
                else for (int x = 0; x < POINTS; x++) pb[x] += p[s][b][x];
            }
            lo_b = 0; hi_b = POINTS - 1;
            while (lo_b <= hi_b && !pb[lo_b]) lo_b++;
            while (lo_b <= hi_b && !pb[hi_b]) hi_b--;
            if (lo_b > hi_b) continue;
            pb_ptr = pb;
        }

        int x_from = max(lo_a, z_from - hi_b);
        int x_to = min(hi_a, z_to - lo_b);
        if (x_from > x_to) continue;

        u64 convolution[PAIRS];
        memset(convolution + z_from, 0, POINTS * sizeof convolution[0]);
        u32 mult = rc->mult;
        for (int x = x_from; x <= x_to; x++)
            if (pa[x])
                add_multiple(convolution + x, pa[x] * mult, pb_ptr,
                             max(lo_b, z_from - x), min(hi_b, z_to - x));
        for (int al = 0; al < pl->n_active; al++) {
            u64 *sum = by_type[al][rc->t_of[al]];
            for (int i = 0; i < POINTS; i++)
                sum[i] += convolution[z_from + i];
        }
    }
    for (int i = 0; i < POINTS; i++)
        for (int t = 0; t < n_types; t++) {
            u64 acc = 0;
            for (int al = 0; al < pl->n_active; al++)
                acc += times(by_type[al][t][i], lambda[pl->active_l[al]]);
            inner[z_from + i][s][t] = acc;
        }
}

static void compute_row(int x, const Types *types, u64 row[POINTS][MAX_TYPES]) {
    memset(row, 0, POINTS * sizeof row[0]);
    for (int y = 0; y < POINTS; y++) {
        row[y][types->of[0][0][0]] += outer[x][y][0];
        row[y][types->of[LABELS - 1][0][0]] += outer[x][y][1];
    }
    for (int k = 0; k < nz_for_x[x]; k++) {
        int z = z_for_x[x][k];
        u64 weight = w_for_x[x][k];
        int y_base = -MAX_S - (z - 2 * MAX_X) + MAX_X;
        int s_from = max(0, -y_base);
        int s_to = min(SUMS - 1, POINTS - 1 - y_base);
        for (int s = s_from; s <= s_to; s++) {
            int y = s + y_base;
            for (int t = 0; t < types->count; t++)
                row[y][t] += times(inner[z][s][t], weight);
        }
    }
}

static void update(int x, u64 row[POINTS][MAX_TYPES]) {
    for (int s = 0; s < SUMS; s++) {
        int z = (s - MAX_S) - (x - MAX_X) + 2 * MAX_X;
        int y = first[z] + MAX_X;
        int from = max(0, -y);
        int to = min(BAND - 1, POINTS - 1 - y);
        u64 tail = 0;
        u32 assigned = 0;
        for (int m = MESSAGES - 1; m > 0; m--) {
            for (int i = from; i <= to; i++)
                tail += times(row[y + i][m], noise[z][i]);
            u64 shifted = tail >> 35;
            u32 total = shifted < density[x] ? (u32)shifted : density[x];
            assert(total >= assigned);
            p[s][m][x] = total - assigned;
            assigned = total;
        }
        p[s][0][x] = density[x] - assigned;
    }
}

int main(void) {
    static Types round_types, last_types;
    static u64 row[POINTS][MAX_TYPES];
    static u128 joint[MAX_TYPES][MAX_TYPES];
    static Plan last_plan;
    read_tables();
    build_z_lookup();
    int rounds = read_number();
    read_types(&round_types);
    read_types(&last_types);
    for (int x = 0; x < POINTS; x++)
        density[x] = read_number();

    for (int s = 0; s < SUMS; s++)
        build_plan_for_s(s, &round_types, &round_plan[s]);

    compute_outer();
    for (int s = 0; s < SUMS; s++)
        memcpy(p[s][0], density, sizeof density);
    for (int k = 0; k < rounds; k++) {
        for (int s = 0; s < SUMS; s++)
            compute_inner_plan(s, round_types.count, &round_plan[s]);
        for (int x = 0; x < POINTS; x++) {
            compute_row(x, &round_types, row);
            update(x, row);
        }
    }

    for (int s = 0; s < SUMS; s++) {
        build_plan_for_s(s, &last_types, &last_plan);
        compute_inner_plan(s, last_types.count, &last_plan);
    }
    for (int x = 0; x < POINTS; x++)
        compute_row(x, &last_types, last[x]);
    for (int x = 0; x < POINTS; x++)
        for (int y = 0; y < POINTS; y++)
            for (int t = 0; t < last_types.count; t++)
                for (int u = 0; u < last_types.count; u++)
                    joint[t][u] += (u128)last[x][y][t] * last[y][x][u] >> 64;
    for (int t = 0; t < last_types.count; t++)
        for (int u = 0; u < last_types.count; u++)
            printf("%" PRIu64 "\n", (u64)(joint[t][u] >> 14));
    return 0;
}
