// Second independent checker in C using unsigned __int128 (exact; inputs < 2^62).
// Usage: check_partition FILE   (format: N, then x0 y0 x1 y1 per line)
#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long u64;
typedef unsigned __int128 u128;
#define MAXK 4096
static u64 R[MAXK][4];
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r");
  if (!f) { perror("open"); return 2; }
  u64 N; if (fscanf(f, "%llu", &N) != 1) return 2;
  int k = 0;
  while (k < MAXK && fscanf(f, "%llu %llu %llu %llu", &R[k][0], &R[k][1], &R[k][2], &R[k][3]) == 4) k++;
  int ok = 1;
  u128 A = (u128)(R[0][2] - R[0][0]) * (R[0][3] - R[0][1]), tot = 0;
  for (int i = 0; i < k; i++) {
    if (!(R[i][0] < R[i][2] && R[i][2] <= N && R[i][1] < R[i][3] && R[i][3] <= N)) { printf("FAIL degenerate %d\n", i); ok = 0; }
    u128 a = (u128)(R[i][2] - R[i][0]) * (R[i][3] - R[i][1]);
    if (a != A) { printf("FAIL area %d\n", i); ok = 0; }
    tot += a;
  }
  if (tot != (u128)N * N) { printf("FAIL total area\n"); ok = 0; }
  for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++) {
    u64 *a = R[i], *b = R[j];
    if (!(a[2] <= b[0] || b[2] <= a[0] || a[3] <= b[1] || b[3] <= a[1])) { printf("FAIL overlap %d %d\n", i, j); ok = 0; }
    u64 wa = a[2] - a[0], ha = a[3] - a[1], wb = b[2] - b[0], hb = b[3] - b[1];
    if ((wa == wb && ha == hb) || (wa == hb && ha == wb)) { printf("FAIL congruent %d %d\n", i, j); ok = 0; }
  }
  // disjoint interiors + total area == N^2 + all inside square  =>  exact cover (measure argument;
  // a union of finitely many closed rectangles of full measure in the square is the square).
  printf("k=%d %s\n", k, ok ? "ALL CHECKS PASS (C)" : "CHECKS FAILED (C)");
  return ok ? 0 : 1;
}
