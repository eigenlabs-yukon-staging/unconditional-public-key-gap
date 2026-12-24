/* Sums for the probabilities of stars and pairs (Appendix A of the paper).
 *
 * Reads the files that sums.c wrote for eta = 1 and eta = -1, and carries out the
 * instructions that patterns.py generates.  Only integers are used.  Apart from
 * the exact subtraction in start(), every operation adds, multiplies, rounds down
 * or omits non-negative numbers, so an overflow could only lower a result. */
#include "tables.h"

#define MAX_TABLES 32
#define MAX_TERMS 8192
enum { END, VERTEX, EDGE };

typedef u32 (*Table)[POINTS][POINTS]; /* [type][x][y]: delta D(x, y), scale 2^35 */
typedef u32 Slice[MAX_TYPES][POINTS];         /* [type][x]: delta D(x, y), scale 2^35 */
/* This label and these sets of types of the two branches give this type. */
typedef struct { int label, left, right, type; } Term;

static Table tables[MAX_TABLES];
static int types[MAX_TABLES];

/* Table 0: singleton intervals for stable arcs, all other mass can use [-6,6]. */
static void start(char **names) {
    static u32 tails[2][POINTS][POINTS][MESSAGES];
    for (int i = 0; i < 2; i++) {
        FILE *file = fopen(names[i], "rb");
        if (!file || fread(tails[i], sizeof tails[i], 1, file) != 1) exit(2);
        fclose(file);
    }
    types[0]=MESSAGES+1;
    tables[0]=calloc(types[0],sizeof(*tables[0]));
    if(!tables[0])exit(2);
    static u32 upper[POINTS][POINTS];
    for(int x=0;x<POINTS;x++)for(int y=0;y<POINTS;y++)upper[x][y]=read_number();
    for (int x=0;x<POINTS;x++) {
        for (int y=0;y<POINTS;y++) {
            int64_t density=upper[x][y], remaining=read_number();
            for (int m = 0; m < MESSAGES; m++) {
                int64_t both = -density + tails[0][x][y][m]
                               + tails[1][POINTS - 1 - x][POINTS - 1 - y][MESSAGES - 1 - m];
                tables[0][m][x][y] = both > 0 ? both : 0;
                remaining -= tables[0][m][x][y];
            }
            tables[0][MESSAGES][x][y] = remaining > 0 ? remaining : 0;
        }
    }
}

static void compute_slice(int table, int y, Slice slice) {
    for(int r=0;r<types[table];r++)
        for(int x=0;x<POINTS;x++)slice[r][x]=tables[table][r][x][y];
}

static void add_types(Slice slice, int set, u32 sum[POINTS]) {
    for (int t = 0; t < MAX_TYPES; t++)
        if (set >> t & 1)
            for (int x = 0; x < POINTS; x++)
                sum[x] += slice[t][x];
}

/* Adds a multiple of the sum for one vertex to a table. */
static void vertex(void) {
    static Term terms[MAX_TERMS];

    int target = read_index(MAX_TABLES), left = read_index(target), right = read_index(target);
    u32 multiple = read_number();
    int count = read_index(MAX_TERMS + 1);
    for (Term *term = terms; term < terms + count; term++) {
        term->label = read_index(LABELS);
        term->left = read_number();
        term->right = read_number();
        term->type = read_index(MAX_TYPES);
        types[target] = max(types[target], term->type + 1);
    }
    if(!tables[target])tables[target]=calloc(MAX_TYPES,sizeof(*tables[target]));
    if(!tables[target])exit(2);
    for(int x=0;x<POINTS;x++){
        Slice left_slice,right_slice;
        compute_slice(left,x,left_slice);compute_slice(right,x,right_slice);
        static u64 inner[LABELS][MAX_TYPES][PAIRS];
        for(int l=0;l<LABELS;l++) if(hi_noise[x][l])memset(inner[l],0,sizeof inner[l]);
        for(const Term *term=terms;term<terms+count;term++){
            int l=term->label;
            if(!hi_noise[x][l])continue;
            u32 a[POINTS]={0},b[POINTS]={0};
            u64 convolution[PAIRS]={0};
            add_types(left_slice,term->left,a);add_types(right_slice,term->right,b);
            int lo=0,hi=POINTS-1;
            while(lo<POINTS&&!b[lo])lo++;
            while(hi>=0&&!b[hi])hi--;
            if(lo>hi)continue;
            for(int z=0;z<POINTS;z++)if(a[z])add_multiple(convolution+z,a[z],b,lo,hi);
            for(int w=lo;w<=hi+POINTS-1;w++)inner[l][term->type][w]+=convolution[w];
        }
        for(int t=0;t<types[target];t++){
            u64 row[POINTS]={0};
            for(int l=0;l<LABELS;l++) if(hi_noise[x][l])
              for(int w=0;w<PAIRS;w++)if(inner[l][t][w]){
                int y=first[x]-w;
                for(int i=max(lo_noise[x][l],-y);i<min(hi_noise[x][l],POINTS-y);i++)
                    row[y+i]+=times(inner[l][t][w],noise[x][l][i]);
              }
            for(int y=0;y<POINTS;y++)tables[target][t][x][y]+=multiple*(u32)(row[y]>>35);
        }
    }
}

/* Prints the sum for an edge over a list of pairs of types, at scale 2^62. */
static void edge(void) {
    int left = read_index(MAX_TABLES), right = read_index(MAX_TABLES);
    u128 sum = 0;
    for (int count = read_number(); count > 0; count--) {
        int t = read_index(MAX_TYPES), u = read_index(MAX_TYPES);
        for (int x = 0; x < POINTS; x++)
            for (int y = 0; y < POINTS; y++)
                sum += (u64)tables[left][t][x][y] * tables[right][u][y][x];
    }
    printf("%" PRIu64 "\n", (u64)(sum >> 8));
}

int main(int argc, char **argv) {
    if (argc != 3) exit(2);
    read_tables();
    start(argv + 1);
    for (int instruction; (instruction = read_number()) != END;)
        instruction == VERTEX ? vertex() : edge();
    return 0;
}
