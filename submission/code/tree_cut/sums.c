/* Sums over the grid for the local rule on the infinite cubic tree (Section 10).
 *
 * Reads its tables from check.py and prints lower bounds for the edge-pair
 * sums that check.py needs.  Only integer arithmetic is used.  Every operation
 * is exact, rounds a non-negative number down, or omits non-negative terms.
 *
 * The table J_k(x, y; l, a, b) of the proof is only needed summed over all
 * (l, a, b) of one "type"; check.py defines the types. */
#include "tables.h"

#define MAX_S 54 /* for intermediate labels we keep |x' + x'' + y| <= MAX_S */
#define SUMS (2 * MAX_S + 1)
#define MAX_Z_PER_X 128

typedef struct { int count; int of[LABELS][MESSAGES][MESSAGES]; } Types;

/* A lower bound for delta phi(x), scale 2^33. */
static u32 density[POINTS];
/* p[s][m][x] = delta p_k(x, s - x; m), scale 2^33; the sum over m is density[x]. */
static u32 p[SUMS][MESSAGES][POINTS];
/* inner[z][s][type]: sum of lambda_l(s) p p over x' + x'' = z and intermediate l, scale 2^66. */
static u64 inner[PAIRS][SUMS][MAX_TYPES];
/* outer[x][y][i]: delta J_k(x, y) for l = -M (i = 0) and l = M (i = 1), scale 2^66. */
static u64 outer[POINTS][POINTS][2];
/* last[x][y][type]: delta J_k(x, y) in the last round, scale 2^66. */
static u64 last[POINTS][POINTS][MAX_TYPES];

/* Precomputed inverse lookup of z such that x = first[z] + i + MAX_X for 0 <= i < BAND. */
static int nz_for_x[POINTS];
static int z_for_x[POINTS][MAX_Z_PER_X];
static u64 w_for_x[POINTS][MAX_Z_PER_X];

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

/* The extreme labels -M and M ignore the messages, so their terms are the same in all rounds. */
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

/* Fills inner[.][s] from p[s].  The types are symmetric in a and b. */
static void compute_inner(int s, const Types *types) {
    const u64 *lambda = label[s - MAX_S + 3 * MAX_X];
    int z_from = s - MAX_S + MAX_X; /* the range of z in which |y| <= MAX_X */
    int z_to = z_from + 2 * MAX_X;
    int lo[MESSAGES], hi[MESSAGES];
    for (int m = 0; m < MESSAGES; m++) {
        int f = 0, t = POINTS - 1;
        while (f <= t && !p[s][m][f]) f++;
        while (f <= t && !p[s][m][t]) t--;
        lo[m] = f;
        hi[m] = t;
    }
    u64 by_type[MID_LABELS][MAX_TYPES][POINTS];
    memset(by_type, 0, sizeof by_type);
    for (int b = 0; b < MESSAGES; b++) {
        if (lo[b] > hi[b]) continue;
        for (int a = 0; a <= b; a++) {
            if (lo[a] > hi[a]) continue;
            int x_from = max(lo[a], z_from - hi[b]);
            int x_to = min(hi[a], z_to - lo[b]);
            if (x_from > x_to) continue;
            u64 convolution[PAIRS];
            memset(convolution + z_from, 0, POINTS * sizeof convolution[0]);
            for (int x = x_from; x <= x_to; x++)
                if (p[s][a][x])
                    add_multiple(convolution + x, p[s][a][x] * (a < b ? 2 : 1), p[s][b],
                                 max(lo[b], z_from - x), min(hi[b], z_to - x));
            for (int l = 1; l <= MID_LABELS; l++) {
                if (!lambda[l]) continue;
                u64 *sum = by_type[l - 1][types->of[l][a][b]];
                for (int i = 0; i < POINTS; i++)
                    sum[i] += convolution[z_from + i];
            }
        }
    }
    for (int i = 0; i < POINTS; i++)
        for (int t = 0; t < types->count; t++) {
            u64 acc = 0;
            for (int l = 1; l <= MID_LABELS; l++)
                if (lambda[l])
                    acc += times(by_type[l - 1][t][i], lambda[l]);
            inner[z_from + i][s][t] = acc;
        }
}

/* row[y][type] = a lower bound for delta J_k(x, y; type), scale 2^66. */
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

/* Sets p[.][.][x] to p_(k+1), from a row of J_k whose types are the outgoing messages. */
static void update(int x, u64 row[POINTS][MAX_TYPES]) {
    for (int s = 0; s < SUMS; s++) {
        int z = (s - MAX_S) - (x - MAX_X) + 2 * MAX_X;
        int y = first[z] + MAX_X;
        int from = max(0, -y);
        int to = min(BAND - 1, POINTS - 1 - y);
        u64 tail = 0;     /* the mass on the messages >= m, rounded down */
        u32 assigned = 0; /* the mass on the messages > m */
        for (int m = MESSAGES - 1; m > 0; m--) {
            for (int i = from; i <= to; i++)
                tail += times(row[y + i][m], noise[z][i]);
            u64 shifted = tail >> 33;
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
    read_tables();
    build_z_lookup();
    int rounds = read_number();
    read_types(&round_types);
    read_types(&last_types);
    for (int x = 0; x < POINTS; x++)
        density[x] = read_number();

    compute_outer();
    for (int s = 0; s < SUMS; s++) /* p_0: all mass on the message -M_MAX */
        memcpy(p[s][0], density, sizeof density);
    for (int k = 0; k < rounds; k++) {
        for (int s = 0; s < SUMS; s++)
            compute_inner(s, &round_types);
        for (int x = 0; x < POINTS; x++) {
            compute_row(x, &round_types, row);
            update(x, row);
        }
    }

    /* joint[t][u] = delta^2 sum over x, y of J(x, y; t) J(y, x; u), printed at scale 2^62. */
    for (int s = 0; s < SUMS; s++)
        compute_inner(s, &last_types);
    for (int x = 0; x < POINTS; x++)
        compute_row(x, &last_types, last[x]);
    for (int x = 0; x < POINTS; x++)
        for (int y = 0; y < POINTS; y++)
            for (int t = 0; t < last_types.count; t++)
                for (int u = 0; u < last_types.count; u++)
                    joint[t][u] += (u128)last[x][y][t] * last[y][x][u] >> 64;
    for (int t = 0; t < last_types.count; t++)
        for (int u = 0; u < last_types.count; u++)
            printf("%" PRIu64 "\n", (u64)(joint[t][u] >> 6));
    return 0;
}
