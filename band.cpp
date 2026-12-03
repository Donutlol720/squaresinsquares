// Tilted-band packer for "Squares in Squares".
//
// Layout for a container of side L: axis-aligned cells packed into the top-left
// and bottom-right corners, separated by a band of w tilted columns, plus an
// axis-aligned staircase h[e] (column heights) at each end of the band.  An evolutionary
// search over (angle, offset, w, staircases) keeps the smallest L found for every n;
// each good layout is also reused for n+2*floor(L)+1 by adding an L-shaped border.
//
// Build: clang++ -O3 -std=c++17 -o band band.cpp     Run: ./band SECONDS OUT.csv
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <random>
#include <thread>
#include <vector>
using namespace std;
const int N = 1000;
const double EPS = 2e-12;      // slack allowed while counting ...
const double DILATE = 2e-11;   // ... more than repaid by spreading the squares out
const int H = 32;
struct P { double th = 0, off = 0; int w = 0; unsigned char h[2][H] = {}; };  // w==0: plain grid
struct Sol { P p; double L = 0, core = 0; int border = 0; };  // core side + L-shaped border layers
struct Sq { double x, y, a; };

static inline int fl(double v) { return (int)floor(v + EPS); }

// Max u over cell [i,i+1]x[j,j+1] intersected with strip v0<v<v1 (-1e9 if disjoint).
static double reach(int i, int j, double s, double c, double v0, double v1) {
  if ((i + 1) * c - j * s <= v0 + EPS || i * c - (j + 1) * s >= v1 - EPS) return -1e9;
  double X = i + 1, Y = j + 1, v = X * c - Y * s;
  if (v > v1) X = (v1 + Y * s) / c;
  else if (v < v0) Y = (X * c - v0) / s;
  return X * s + Y * c;
}

// Number of squares of layout p in side L; optionally emits them.
static int build(const P& p, double L, vector<Sq>* out) {
  int k = fl(L);
  if (p.w == 0) {
    if (out) for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) out->push_back({i + .5, j + .5, 0});
    return k * k;
  }
  for (int i = 0; i < min(H, k); i++)         // end staircases must not meet
    if (p.h[0][i]) for (int j = max(0, (int)(L - i) - 3); j < min(H, k); j++)
      if (p.h[1][j] && i + j + 2 > L + EPS && p.h[0][i] + p.h[1][j] > L + EPS) return 0;
  double s = sin(p.th), c = cos(p.th);
  double mid = L / 2 * (c - s) + p.off, lo = mid - p.w / 2.0, hi = mid + p.w / 2.0;
  int total = 0, A[40], B[40];
  // A[j]: cells in j-th row from the top (left anchored); B[j]: from the bottom (right anchored).
  for (int j = 0; j < k; j++) {
    A[j] = max(0, min(k, fl((lo + (L - j - 1) * s) / c)));
    B[j] = max(0, min(k, fl(L - (hi + (j + 1) * s) / c)));
    total += A[j] + B[j];
  }
  if (out) for (int j = 0; j < k; j++) {
    for (int i = 0; i < A[j]; i++) out->push_back({i + .5, L - j - .5, 0});
    for (int i = 0; i < B[j]; i++) out->push_back({L - i - .5, j + .5, 0});
  }
  // End staircases. The top-right end is the bottom-left one seen after a half turn,
  // under which A and B swap and the strip [lo,hi] maps to [T-hi, T-lo], T=L(c-s).
  double T = L * (c - s);
  vector<double> lim[2];
  for (int e = 0; e < 2; e++) {
    const unsigned char* h = p.h[e]; const int *a = e ? B : A, *b = e ? A : B;
    double l0 = e ? T - hi : lo;
    lim[e].assign(p.w, -1e9);
    for (int q = 0; q < p.w; q++) {
      double v0 = l0 + q, v1 = v0 + 1;
      lim[e][q] = max(-v0 * c / s, v1 * s / c);
    }
    for (int i = 0; i < min(H, k); i++) for (int j = 0; j < h[i]; j++) {
      if (j >= k || b[j] > L - i - 1 + EPS) continue;
      bool ok = true;                       // clash with top-anchored cells in column i?
      for (int r = k - 1; r >= 0 && L - r - 1 < j + 1 - EPS; r--) if (a[r] > i) ok = false;
      if (!ok) continue;
      total++;
      if (out) out->push_back(e ? Sq{L - i - .5, L - j - .5, 0} : Sq{i + .5, j + .5, 0});
      int q0 = max(0, (int)floor(i * c - (j + 1) * s - l0) - 1), q1 = min(p.w - 1, (int)floor((i + 1) * c - j * s - l0) + 1);
      for (int q = q0; q <= q1; q++) lim[e][q] = max(lim[e][q], reach(i, j, s, c, l0 + q, l0 + q + 1));
    }
  }
  double U = L * (s + c);
  for (int q = 0; q < p.w; q++) {
    double u0 = lim[0][q], u1 = U - lim[1][p.w - 1 - q];
    int m = max(0, fl(u1 - u0)); total += m;
    if (out) for (int t = 0; t < m; t++) {
      double u = u0 + t + .5, v = lo + q + .5;
      out->push_back({u * s + v * c, u * c - v * s, -p.th});
    }
  }
  return total;
}

static vector<Sq> realise(const Sol& S, int n) {
  vector<Sq> o; double L = S.core;
  build(S.p, L, &o);
  for (int b = 0; b < S.border; b++) {
    int k = fl(L);
    for (int i = 0; i <= k; i++) o.push_back({i + .5, L + .5, 0});
    for (int i = 0; i < k; i++) o.push_back({L + .5, i + .5, 0});
    L += 1;
  }
  if ((int)o.size() < n) { fprintf(stderr, "short packing n=%d: %zu\n", n, o.size()); exit(1); }
  o.resize(n);
  for (auto& q : o) q.x *= 1 + DILATE, q.y *= 1 + DILATE;
  return o;
}

static Sol best[N + 2];
static mutex mu;
static void offer(int cnt, Sol S) {      // record S for its count, smaller n, and bordered sizes
  lock_guard<mutex> g(mu);
  for (; cnt > 0; S.border++) {
    for (int m = min(cnt, N); m > 0 && best[m].L > S.L + 1e-14; m--) best[m] = S;
    if (cnt >= N) break;
    cnt += 2 * fl(S.L) + 1; S.L += 1;
  }
}

static void triangle(unsigned char* h, int a, int b) {  // staircase with legs a (wide) x b (high)
  for (int i = 0; i < H; i++) h[i] = i < a ? max(0, (int)ceil(b * (1 - (double)i / a))) : 0;
}

// Optimal staircase for end e of the band, when its columns stop at heights t + integer:
// keep as many grid cells + tilted squares as possible = maximum independent set in a
// bipartite conflict graph, read off a maximum matching (Koenig).
static void solveEnd(P& p, double L, int e, double t) {
  int k = fl(L);
  double s = sin(p.th), c = cos(p.th), T = L * (c - s), mid = T / 2 + p.off;
  double lo = e ? T - mid - p.w / 2.0 : mid - p.w / 2.0, hi = lo + p.w;
  int G = min(min(H, k), (int)(1.5 * p.w) + 3);
  double cap = L * (s + c) / 2;
  struct Cell { int i, j; }; vector<Cell> cells; vector<vector<int>> adj; vector<int> base(p.w + 1);
  vector<double> start(p.w); vector<int> len(p.w);
  auto inBand = [&](int i, int j) {
    if (i + j >= G || (i + 1) * s + (j + 1) * c > cap) return false;
    // skip cells overlapped by the corner-anchored cells on either side of the band
    int row = fl(L - j - 1);                          // lowest top-anchored row entirely above cell
    for (int q = row; q < k && L - q - 1 < j + 1 - EPS; q++)
      if (L - q > j + EPS && fl((lo + (L - q - 1) * s) / c) > i) return false;
    return max(0, fl(L - (hi + (j + 1) * s) / c)) <= L - i - 1 + EPS;
  };
  double top = 0;
  for (int i = 0; i < G; i++) for (int j = 0; i + j < G; j++)
    if (inBand(i, j)) { cells.push_back({i, j}); top = max(top, (i + 1) * s + (j + 1) * c); }
  for (int q = 0; q < p.w; q++) {
    double v0 = lo + q, wall = max(-v0 * c / s, (v0 + 1) * s / c);
    start[q] = t + ceil(wall - t - EPS); len[q] = max(0, (int)ceil(top - start[q]));
    base[q + 1] = base[q] + len[q];
  }
  int nt = base[p.w], nc = cells.size(); adj.resize(nc);
  for (int a = 0; a < nc; a++) for (int q = 0; q < p.w; q++) {
    double u = reach(cells[a].i, cells[a].j, s, c, lo + q, lo + q + 1);
    for (int m = 0; m < len[q] && start[q] + m < u - EPS; m++) adj[a].push_back(base[q] + m);
  }
  vector<int> mt(nt, -1), mc(nc, -1), seen(nt, -1); vector<char> vis(nc, 0);
  struct Aug { vector<vector<int>>& adj; vector<int>&mt, &mc, &seen; int stamp = 0;
    bool go(int a) {
      for (int b : adj[a]) if (mt[b] < 0) { mt[b] = a; mc[a] = b; return true; }
      for (int b : adj[a]) if (seen[b] != stamp) { seen[b] = stamp; if (go(mt[b])) { mt[b] = a; mc[a] = b; return true; } }
      return false;
    } } aug{adj, mt, mc, seen};
  for (int a = 0; a < nc; a++) { aug.stamp = a; aug.go(a); }
  vector<int> st; for (int a = 0; a < nc; a++) if (mc[a] < 0) vis[a] = 1, st.push_back(a);
  while (!st.empty()) { int a = st.back(); st.pop_back();
    for (int b : adj[a]) if (mt[b] >= 0 && !vis[mt[b]]) vis[mt[b]] = 1, st.push_back(mt[b]); }
  fill(p.h[e], p.h[e] + H, 0);
  for (int a = 0; a < nc; a++) if (vis[a]) p.h[e][cells[a].i] = max<int>(p.h[e][cells[a].i], cells[a].j + 1);
}

// phase at the far end for which columns starting at phase t have whole length
static double L_PHASE(double L, const P& p, double t) { double u = L * (sin(p.th) + cos(p.th)) - t; return u - floor(u); }

static void worker(int id, chrono::steady_clock::time_point end) {
  mt19937_64 r(id * 7919 + 1);
  uniform_real_distribution<double> U(0, 1); normal_distribution<double> G;
  vector<Sol> loc(N + 2);                   // periodically refreshed copy, avoids lock contention
  for (long it = 0;; it++) {
    if ((it & 1023) == 0) {
      if (chrono::steady_clock::now() > end) return;
      lock_guard<mutex> g(mu); copy(best, best + N + 2, loc.begin());
    }
    int n = 2 + r() % (N - 1);
    if (loc[n].L * loc[n].L < n + 1e-6) continue;
    P p; bool fresh = false; double target = loc[n].L - 1e-12;
    if (U(r) < 0.25) { fresh = true;                                 // fresh layout
      p.w = 1 + (int)(pow(U(r), 2) * sqrt(n)); p.th = U(r) < .4 ? M_PI / 4 : U(r) * M_PI / 4 + 1e-3;
      p.off = U(r) < .3 ? 0 : G(r) * 2; for (auto& h : p.h) { int a = r() % (p.w + 3); triangle(h, a, U(r) < .6 ? a : r() % (p.w + 3)); }
    } else {                                            // mutate an archived one
      int m = n;
      if (U(r) < .6) { int k = (int)sqrt(n); m = n + (int)(r() % 7) - 3 + ((int)(r() % 5) - 2) * 2 * k; }
      if (m < 2 || m > N) continue;
      p = loc[m].p;
      if (!p.w) continue;
      double sc = pow(10, -10 * U(r));
      if (U(r) < .7) p.th += G(r) * sc * .3;
      if (U(r) < .7) p.off += G(r) * sc;
      if (U(r) < .15) p.w += (int)(r() % 3) - 1;
      for (auto& h : p.h) {
        double z = U(r);
        if (z < .08) { int a = r() % (p.w + 3); triangle(h, a, U(r) < .6 ? a : r() % (p.w + 3)); }
        else if (z < .4) for (int t = 1 + r() % 3; t--;) {           // add or remove one cell/row/column
          int len = 0; while (len < H && h[len]) len++;
          int i = r() % min(H, len + 1);
          if (U(r) < .5) { if (h[i] < H) h[i]++; } else if (h[i]) h[i]--;
          for (int j = 1; j < H; j++) h[j] = min(h[j], h[j - 1]);
        }
      }
    }
    if (p.w < 1 || p.w > 45 || p.th < 1e-3 || p.th > M_PI / 4 + 1e-9) continue;
    if (fresh ? U(r) < .9 : U(r) < .15) {
      double t = U(r) * 1.0;
      solveEnd(p, target, 0, t);
      if (p.off == 0) copy(p.h[0], p.h[0] + H, p.h[1]);
      else solveEnd(p, target, 1, U(r) < .5 ? L_PHASE(target, p, t) : U(r));
    }
    int got = build(p, target, nullptr);
    if (got < n) continue;
    double a = max(sqrt((double)n), target - 1), b = target;   // shrink the box for this layout
    for (int t = 0; t < 45; t++) { double m = (a + b) / 2; (build(p, m, nullptr) >= n ? b : a) = m; }
    offer(got, {p, target, target, 0});
    offer(build(p, b, nullptr), {p, b, b, 0});
  }
}

int main(int argc, char** argv) {
  double secs = argc > 1 ? atof(argv[1]) : 60; const char* path = argc > 2 ? argv[2] : "submission.csv";
  for (int n = 1; n <= N; n++) best[n].L = best[n].core = ceil(sqrt((double)n) - 1e-12);
  auto t0 = chrono::steady_clock::now();
  auto score = [] { double s = 0; for (int n = 1; n <= N; n++) s += best[n].L / sqrt((double)n) - 1; return s; };
  for (int step = 1; step <= 10; step++) {
    vector<thread> T; auto end = t0 + chrono::milliseconds((long)(secs * 100 * step));
    for (unsigned i = 0; i < thread::hardware_concurrency(); i++) T.emplace_back(worker, step * 1000 + i, end);
    for (auto& t : T) t.join();
    printf("%3d0%%  score %.8f\n", step, score()); fflush(stdout);
  }
  FILE* f = fopen(path, "w"); long id = 0;
  fprintf(f, "id,n,square_id,x,y,angle\n");
  for (int n = 1; n <= N; n++) {
    auto o = realise(best[n], n);
    for (int i = 0; i < n; i++) fprintf(f, "%ld,%d,%d,%.17g,%.17g,%.17g\n", id++, n, i, o[i].x, o[i].y, o[i].a);
  }
  fclose(f);
}
