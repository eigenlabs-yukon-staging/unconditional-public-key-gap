/* Sums over the grid for the local rule (Section 7 of the paper).
 *
 * Reads its tables from check.py and prints lower bounds for the sums that
 * check.py needs.  Only integers are used.  Every operation is exact, rounds a
 * non-negative number down, or omits non-negative terms.
 *
 * The table J_k(x, y; l, a, b) of the paper is only needed summed over all
 * (l, a, b) of one "type"; check.py defines the types.  The final table groups triples by their two effects on the colors. */
#include "tables.h"

/* For interior labels we keep |x' + x'' + y| <= MAX_S. */
#define SUMS (2 * MAX_S + 1)

typedef struct { int count; int of[LABELS][MESSAGES][MESSAGES]; } Types;

/* A lower bound for delta phi(x), scale 2^35. */
static u32 density[POINTS];
/* p[s][m][x] = delta p_k(x, s - x; m), scale 2^35; the sum over m is density[x]. */
static u32 p[SUMS][MESSAGES][POINTS];
/* inner[z][s][type]: sum of lambda_l(s) p p over x' + x'' = z and interior l, scale 2^70. */
static u64 inner[PAIRS][SUMS][MAX_TYPES];
/* outer[x][y][i]: delta J_k(x, y) for l = -M (i = 0) and l = M (i = 1), scale 2^70. */
static u64 outer[POINTS][POINTS][2];
/* last[x][y][type]: delta J_k(x, y) in the last round, scale 2^70. */
static u64 previous[POINTS][POINTS][MAX_TYPES];
static u64 last[POINTS][POINTS][MAX_TYPES];

static void read_types(Types *types) {
    types->count = read_index(MAX_TYPES + 1);
    for (int l = 0; l < LABELS; l++)
        for (int a = 0; a < MESSAGES; a++)
            for (int b = 0; b < MESSAGES; b++)
                types->of[l][a][b] = read_index(types->count);
}

/* The labels -M and M ignore the messages, so their terms are the same in all rounds. */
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
                outer[x][y][1] += times(weight, label[z + y][LABELS-1]);
            }
        }
}

/* Fills inner[.][s] from p[s].  The types are symmetric in a and b. */
static void compute_inner(int s, const Types *types) {
    const u64 *lambda = label[s - MAX_S + 3 * MAX_X];
    int z_from = s - MAX_S + MAX_X; /* the range of z in which |y| <= MAX_X */
    int z_to = z_from + 2 * MAX_X;
    /* At a given s all the child pairs with the same outgoing
       type have a common weight. Suppress zero-weight label classes. */
    u64 by_type[MAX_TYPES][POINTS] = {{0}};
    for (int i = 0; i < POINTS; i++)
        for (int t = 0; t < types->count; t++)
            inner[z_from + i][s][t] = 0;
    int active[2*M], n = 0;
    for (int l = 1; l < LABELS-1; l++)
        if (lambda[l]) active[n++] = l;
    if (!n) return;
    for (int b = 0; b < MESSAGES; b++) {
        int from = 0, to = POINTS - 1;
        while (from <= to && !p[s][b][from]) from++;
        while (from <= to && !p[s][b][to]) to--;
        if (from > to) continue;
        for (int a = 0; a <= b; a++) {
            u64 convolution[PAIRS] = {0};
            for (int x = 0; x < POINTS; x++)
                if (p[s][a][x])
                    add_multiple(convolution + x, (u32)((u64)p[s][a][x] * (a < b ? 2U : 1U)), p[s][b],
                                 max(from, z_from - x), min(to, z_to - x));
            for (int j = 0; j < n; j++) {
                int l = active[j], t = types->of[l][a][b];
                u64 w = lambda[l];
                for (int i = 0; i < POINTS; i++)
                    by_type[t][i] += times(convolution[z_from + i], w);
            }
        }
    }
    for (int i = 0; i < POINTS; i++)
        for (int t = 0; t < types->count; t++)
            inner[z_from + i][s][t] = by_type[t][i];
}

/* row[y][type] = a lower bound for delta J_k(x, y; type), scale 2^70. */
static void compute_row(int x, const Types *types, u64 row[POINTS][MAX_TYPES]) {
    memset(row, 0, POINTS * sizeof row[0]);
    for (int y = 0; y < POINTS; y++) {
        row[y][types->of[0][0][0]] += outer[x][y][0];
        row[y][types->of[LABELS-1][0][0]] += outer[x][y][1];
    }
    for (int z = 0; z < PAIRS; z++) {
        int i = x - MAX_X - first[z];
        if (i < 0 || i >= BAND) continue;
        u64 weight = noise[z][i];
        for (int s = 0; s < SUMS; s++) {
            int y = (s - MAX_S) - (z - 2 * MAX_X) + MAX_X;
            if (y < 0 || y >= POINTS) continue;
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
            assert((tail >> 35) < ((u64)1 << 32));
            u32 total = (tail >> 35) < density[x] ? (u32)(tail >> 35) : density[x];
            assert(total >= assigned);
            p[s][m][x] = total - assigned;
            assigned = total;
        }
        p[s][0][x] = density[x] - assigned;
    }
}

/* Writes the sums of a row of J_k over the outgoing messages >= m, at scale 2^35. */
static void write_tails(FILE *file, u64 row[POINTS][MAX_TYPES]) {
    u32 tails[POINTS][MESSAGES];
    for (int y = 0; y < POINTS; y++) {
        u64 tail = 0;
        for (int m = MESSAGES - 1; m >= 0; m--) {
            tail += row[y][m];
            tails[y][m] = tail >> 35;
        }
    }
    if (fwrite(tails, sizeof tails, 1, file) != 1) exit(2);
}

int main(int argc, char **argv) {
    static Types round_types, last_types;
    static u64 row[POINTS][MAX_TYPES];
    static u128 joint[MAX_TYPES][MAX_TYPES];
    FILE *file = argc == 2 ? fopen(argv[1], "wb") : NULL;
    if (!file) exit(2);
    read_tables();
    int rounds = read_number();
    int written_round = read_number();
    int base = read_index(MESSAGES);
    read_types(&round_types);
    read_types(&last_types);
    for (int x = 0; x < POINTS; x++)
        density[x] = read_number();

    compute_outer();
    for (int s = 0; s < SUMS; s++) /* p_0: all mass on the initial message */
        memcpy(p[s][base], density, sizeof density);
    for (int k = 0; k < rounds; k++) {
        if (k+1 == rounds) {
            for (int s = 0; s < SUMS; s++)
                compute_inner(s, &last_types);
            for (int x = 0; x < POINTS; x++)
                compute_row(x, &last_types, previous[x]);
        }
        for (int s = 0; s < SUMS; s++)
            compute_inner(s, &round_types);
        for (int x = 0; x < POINTS; x++) {
            compute_row(x, &round_types, row);
            if (k + 1 == written_round) write_tails(file, row);
            update(x, row);
        }
    }

    if (fclose(file)) exit(2);
    /* The first matrix pairs J_(N+1) at u with J_N at v.
       The second uses the same time on both sides, N for the
       increasing trajectory and N+1 for the decreasing one. */
    for (int s = 0; s < SUMS; s++)
        compute_inner(s, &last_types);
    for (int x = 0; x < POINTS; x++)
        compute_row(x, &last_types, last[x]);
    for (int pass = 0; pass < 2; pass++) {
        memset(joint, 0, sizeof joint);
        u64 (*left)[POINTS][MAX_TYPES] = pass && !base ? previous : last;
        u64 (*right)[POINTS][MAX_TYPES] = pass && base ? last : previous;
        for (int x = 0; x < POINTS; x++)
            for (int y = 0; y < POINTS; y++)
                for (int t = 0; t < last_types.count; t++)
                    for (int u = 0; u < last_types.count; u++)
                        joint[t][u] += (u128)left[x][y][t] * right[y][x][u] >> 64;
        for (int t = 0; t < last_types.count; t++)
            for (int u = 0; u < last_types.count; u++) {
                assert((joint[t][u] >> 14) <= UINT64_MAX);
                printf("%" PRIu64 "\n", (u64)(joint[t][u] >> 14));
            }
    }
    return 0;
}
