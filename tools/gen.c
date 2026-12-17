// Mosaic floorplan generator (same top-left insertion tree as floorplan.py), C port.
// Prints the floorplans with k rooms that pass filter F2 (no two rooms with the same (L,R) or the
// same (B,T) segments), one per line: "L R B T L R B T ..." per room.
// Usage: gen K [MOD RES]   -- only the subtrees whose depth-SPLIT ancestor index % MOD == RES (parallel).
// Prints the total count of floorplans to stderr (checked against the Baxter numbers).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MK 20
#define MS (MK + 4)
typedef struct {
  int n, ns;
  unsigned char room[MK][4];
  unsigned char so[MS];         // 0 = V, 1 = H
  unsigned char la[MS], lb[MS]; // list lengths
  unsigned char a[MS][MK], b[MS][MK];
} FP;
static int K, MOD = 1, RES = 0, SPLIT = 5;
static long long total = 0, good = 0, splitctr = 0;

static int f2_ok(const FP *f) {
  for (int i = 0; i < f->n; i++)
    for (int j = i + 1; j < f->n; j++) {
      if (f->room[i][0] == f->room[j][0] && f->room[i][1] == f->room[j][1]) return 0;
      if (f->room[i][2] == f->room[j][2] && f->room[i][3] == f->room[j][3]) return 0;
    }
  return 1;
}

static int SYMRED = 0, CODEOUT = 0;
static long long reps = 0, orbsum = 0;
// Top-left deletion code of a floorplan given only rooms (L,R,B,T): sequence of (type,i).
// type 0 = V-insertion (corner is a T with the horizontal continuing, or the room spans the full height), type 1 = H.
static int delcode(int n, unsigned char rm[][4], int *code) {
  unsigned char r[MK][4]; int alive[MK];
  memcpy(r, rm, (size_t)n * 4);
  for (int i = 0; i < n; i++) alive[i] = 1;
  int len = 0;
  for (int cnt = n; cnt > 1; cnt--) {
    int R = -1;
    for (int i = 0; i < n; i++) if (alive[i] && r[i][0] == 0 && r[i][3] == 3) { R = i; break; }
    if (R < 0) return -1;
    int s = r[R][1], h = r[R][2], type;
    if (h == 2) type = 0;
    else if (s == 1) type = 1;
    else {
      int tee = 0, tri = 0;
      for (int i = 0; i < n; i++) if (alive[i] && i != R) {
        if (r[i][0] == s && r[i][2] == h) tee = 1;
        if (r[i][1] == s && r[i][3] == h) tri = 1;
      }
      if (tee == tri) return -2;   // must be exactly one
      type = tee ? 0 : 1;
    }
    int c = 0;
    if (type == 0) { for (int i = 0; i < n; i++) if (alive[i] && i != R && r[i][0] == s) { r[i][0] = 0; c++; } }
    else { for (int i = 0; i < n; i++) if (alive[i] && i != R && r[i][3] == h) { r[i][3] = 3; c++; } }
    alive[R] = 0;
    code[len++] = type * 64 + c;
  }
  return len;
}
static void image(int n, unsigned char src[][4], unsigned char dst[][4], int g) {
  // g bit0: reflect x, bit1: reflect y, bit2: transpose (applied after reflections)
  for (int i = 0; i < n; i++) {
    int L = src[i][0], R = src[i][1], B = src[i][2], T = src[i][3];
    if (g & 1) { int t = L; L = R; R = t; L = (L == 1) ? 0 : L; R = (R == 0) ? 1 : R; }
    if (g & 2) { int t = B; B = T; T = t; B = (B == 3) ? 2 : B; T = (T == 2) ? 3 : T; }
    if (g & 4) {
      int nL = (B == 2) ? 0 : B, nR = (T == 3) ? 1 : T, nB = (L == 0) ? 2 : L, nT = (R == 1) ? 3 : R;
      L = nL; R = nR; B = nB; T = nT;
    }
    dst[i][0] = L; dst[i][1] = R; dst[i][2] = B; dst[i][3] = T;
  }
}
static int is_canonical(const FP *f) {
  int c0[MK], c1[MK]; unsigned char im[MK][4];
  int n = f->n;
  int l0 = delcode(n, (unsigned char (*)[4])f->room, c0);
  if (l0 != n - 1) { fprintf(stderr, "delcode error %d\n", l0); exit(3); }
  for (int g = 1; g < 8; g++) {
    image(n, (unsigned char (*)[4])f->room, im, g);
    int l1 = delcode(n, im, c1);
    if (l1 != n - 1) { fprintf(stderr, "delcode error img %d %d\n", g, l1); exit(3); }
    int cmp = memcmp(c1, c0, sizeof(int) * (n - 1));
    for (int q = 0; q < n - 1; q++) { if (c1[q] != c0[q]) { cmp = c1[q] < c0[q] ? -1 : 1; break; } cmp = 0; }
    if (cmp < 0) return 0;
  }
  // orbit size = number of distinct image codes
  int codes[8][MK]; int nd = 0;
  for (int g = 0; g < 8; g++) {
    image(n, (unsigned char (*)[4])f->room, im, g);
    delcode(n, im, c1);
    int dup = 0;
    for (int q = 0; q < nd; q++) if (!memcmp(codes[q], c1, sizeof(int) * (n - 1))) dup = 1;
    if (!dup) memcpy(codes[nd++], c1, sizeof(int) * (n - 1));
  }
  orbsum += nd;
  return 1;
}

static void out(const FP *f) {
  char buf[MK * 16], *p = buf;
  for (int i = 0; i < f->n; i++)
    p += sprintf(p, "%s%d %d %d %d", i ? " " : "", f->room[i][0], f->room[i][1], f->room[i][2], f->room[i][3]);
  *p++ = '\n'; *p = 0;
  fputs(buf, stdout);
}

static void rec(const FP *f) {
  if (f->n == SPLIT && MOD > 1) {
    if ((splitctr++ % MOD) != RES) return;
  }
  if (f->n == K) {
    total++;
    if (CODEOUT) {
      int c[MK]; int l = delcode(f->n, (unsigned char (*)[4])f->room, c);
      if (l != f->n - 1) { fprintf(stderr, "delcode error\n"); exit(3); }
      for (int q = 0; q < l; q++) printf("%d ", c[q]);
      printf("\n");
      return;
    }
    if (f2_ok(f)) { good++; if (!SYMRED || is_canonical(f)) { reps++; out(f); } }
    return;
  }
  FP c;
  // V_i insertions
  int m = f->lb[0];
  for (int i = 1; i <= m; i++) {
    c = *f;
    int R = c.n, s = c.ns;
    const unsigned char *left = f->b[0];
    int li = left[m - i];
    int h = (i < m) ? f->room[li][2] : 2;
    c.so[s] = 0; c.la[s] = 1; c.a[s][0] = R; c.lb[s] = i;
    for (int q = 0; q < i; q++) { c.b[s][q] = left[m - i + q]; c.room[left[m - i + q]][0] = s; }
    c.room[R][0] = 0; c.room[R][1] = s; c.room[R][2] = h; c.room[R][3] = 3;
    c.lb[0] = m - i + 1; c.b[0][m - i] = R;
    // prepend R to above-list of h
    memmove(c.b[h] + 1, f->b[h], f->lb[h]); c.b[h][0] = R; c.lb[h] = f->lb[h] + 1;
    // prepend R to below-list of top
    memmove(c.a[3] + 1, f->a[3], f->la[3]); c.a[3][0] = R; c.la[3] = f->la[3] + 1;
    c.n++; c.ns++;
    rec(&c);
  }
  // H_i insertions
  m = f->la[3];
  for (int i = 1; i <= m; i++) {
    c = *f;
    int R = c.n, s = c.ns;
    const unsigned char *top = f->a[3];
    int ti = top[i - 1];
    int v = (i < m) ? f->room[ti][1] : 1;
    c.so[s] = 1; c.la[s] = i; c.lb[s] = 1; c.b[s][0] = R;
    for (int q = 0; q < i; q++) { c.a[s][q] = top[q]; c.room[top[q]][3] = s; }
    c.room[R][0] = 0; c.room[R][1] = v; c.room[R][2] = s; c.room[R][3] = 3;
    c.a[3][0] = R; memcpy(c.a[3] + 1, top + i, m - i); c.la[3] = m - i + 1;
    c.a[v][f->la[v]] = R; c.la[v] = f->la[v] + 1;
    c.b[0][f->lb[0]] = R; c.lb[0] = f->lb[0] + 1;
    c.n++; c.ns++;
    rec(&c);
  }
}

int main(int argc, char **argv) {
  K = atoi(argv[1]);
  if (argc > 3) { MOD = atoi(argv[2]); RES = atoi(argv[3]); }
  if (getenv("SYMRED")) SYMRED = 1;
  if (getenv("CODEOUT")) CODEOUT = 1;
  if (K < SPLIT + 1) MOD = 1;
  static FP f;
  memset(&f, 0, sizeof f);
  f.n = 1; f.ns = 4;
  f.room[0][0] = 0; f.room[0][1] = 1; f.room[0][2] = 2; f.room[0][3] = 3;
  f.so[0] = 0; f.so[1] = 0; f.so[2] = 1; f.so[3] = 1;
  f.lb[0] = 1; f.b[0][0] = 0; f.la[1] = 1; f.a[1][0] = 0;
  f.lb[2] = 1; f.b[2][0] = 0; f.la[3] = 1; f.a[3][0] = 0;
  rec(&f);
  fprintf(stderr, "k=%d total=%lld F2=%lld reps=%lld orbitsum=%lld\n", K, total, good, reps, orbsum);
  return 0;
}
