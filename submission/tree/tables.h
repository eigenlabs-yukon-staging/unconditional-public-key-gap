/* The tables that check.py passes to sums.c.
 *
 * The integer x stands for the grid point x * delta, and arrays are indexed from
 * the smallest value.  An integer n "at scale 2^s" stands for n / 2^s. */
#include <assert.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef MAX_X
#define MAX_X 380
#endif
#ifndef M
#define M 6
#endif
#ifndef MAX_S
#define MAX_S 102
#endif
#ifndef BAND
#define BAND 91
#endif
_Static_assert(MAX_S <= MAX_X, "inner index range");
#define POINTS (2 * MAX_X + 1)
#define PAIRS (4 * MAX_X + 1)
#define MESSAGES (2*M+1)
#define LABELS (2*M)
#define MAX_TYPES (5*M)

typedef uint32_t u32;
typedef uint64_t u64;
typedef unsigned __int128 u128;

/* Lower bounds for the following numbers. */
static int first[POINTS], lo_noise[POINTS][LABELS], hi_noise[POINTS][LABELS];
static u64 noise[POINTS][LABELS][BAND]; /* product of residual kernel and conditional label probability, scale 2^63 */
static int outer;
static int min(int a, int b) { return a < b ? a : b; }
static int max(int a, int b) { return a > b ? a : b; }

/* Multiplies by a factor at scale 2^63. */
static u64 times(u64 value, u64 factor) { return (u128)value * factor >> 63; }

static void add_multiple(u64 *restrict sum, u32 factor, const u32 *restrict terms, int from, int to) {
    for (int i = from; i <= to; i++)
        sum[i] += (u64)factor * terms[i];
}

static int64_t read_number(void) {
    int64_t value;
    if (scanf("%" SCNd64, &value) != 1) exit(2);
    return value;
}

/* A number from 0 to bound - 1. */
static int read_index(int bound) {
    int64_t value = read_number();
    if (value < 0 || value >= bound) exit(2);
    return value;
}

static void read_tables(void) {
    if (read_number() != MAX_X || read_number() != BAND) exit(2);
    outer=read_index(MAX_X+1);
    for (int x = 0; x < POINTS; x++) {
        first[x] = read_number();
        for (int l=0;l<LABELS;l++){
            lo_noise[x][l]=BAND;
            for (int i=0;i<BAND;i++){
                noise[x][l][i]=read_number();
                if(noise[x][l][i]){
                    lo_noise[x][l]=min(i,lo_noise[x][l]);
                    hi_noise[x][l]=i+1;
                }
            }
        }
    }
}
