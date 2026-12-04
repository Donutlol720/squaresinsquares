// Rectangular cores for compose.cpp: the tilted-band family of band.cpp in (a+f) x (b+f) boxes.
// Build: clang++ -O3 -std=c++17 -o rects rects.cpp     Run: ./rects SECONDS cores.txt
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
static int build(const P& p, double X, double Y, vector<Sq>* out) {
  int kx = fl(X), ky = fl(Y);
  for (int i = 0; i < min(H, kx); i++)        // end staircases must not meet
    if (p.h[0][i]) for (int j = max(0, (int)(X - i) - 3); j < min(H, kx); j++)
      if (p.h[1][j] && i + j + 2 > X + EPS && p.h[0][i] + p.h[1][j] > Y + EPS) return 0;
  double s = sin(p.th), c = cos(p.th);
  double mid = (X * c - Y * s) / 2 + p.off, lo = mid - p.w / 2.0, hi = mid + p.w / 2.0;
  int total = 0, A[40], B[40];
  // A[j]: cells in j-th row from the top (left anchored); B[j]: from the bottom (right anchored).
  for (int j = 0; j < ky; j++) {
    A[j] = max(0, min(kx, fl((lo + (Y - j - 1) * s) / c)));
    B[j] = max(0, min(kx, fl(X - (hi + (j + 1) * s) / c)));
    total += A[j] + B[j];
  }
  if (out) for (int j = 0; j < ky; j++) {
    for (int i = 0; i < A[j]; i++) out->push_back({i + .5, Y - j - .5, 0});
    for (int i = 0; i < B[j]; i++) out->push_back({X - i - .5, j + .5, 0});
  }
  // End staircases. The top-right end is the bottom-left one seen after a half turn,
  // under which A and B swap and the strip [lo,hi] maps to [T-hi, T-lo], T=L(c-s).
  double T = X * c - Y * s;
  vector<double> lim[2];
  for (int e = 0; e < 2; e++) {
    const unsigned char* h = p.h[e]; const int *a = e ? B : A, *b = e ? A : B;
    double l0 = e ? T - hi : lo;
    lim[e].assign(p.w, -1e9);
    for (int q = 0; q < p.w; q++) {
      double v0 = l0 + q, v1 = v0 + 1;
      lim[e][q] = max(-v0 * c / s, v1 * s / c);
    }
    for (int i = 0; i < min(H, kx); i++) for (int j = 0; j < h[i]; j++) {
      if (j >= ky || b[j] > X - i - 1 + EPS) continue;
      bool ok = true;                       // clash with top-anchored cells in column i?
      for (int r = ky - 1; r >= 0 && Y - r - 1 < j + 1 - EPS; r--) if (a[r] > i) ok = false;
      if (!ok) continue;
      total++;
      if (out) out->push_back(e ? Sq{X - i - .5, Y - j - .5, 0} : Sq{i + .5, j + .5, 0});
      int q0 = max(0, (int)floor(i * c - (j + 1) * s - l0) - 1), q1 = min(p.w - 1, (int)floor((i + 1) * c - j * s - l0) + 1);
      for (int q = q0; q <= q1; q++) lim[e][q] = max(lim[e][q], reach(i, j, s, c, l0 + q, l0 + q + 1));
    }
  }
  double U = X * s + Y * c;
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


// best[a][b][g]: smallest f such that a*b+g squares fit in (a+f) x (b+f)
const int M = 31, GM = 14;
struct Ent { P p; double f = 1; };
static Ent best[M + 1][M + 1][GM + 1];
static mutex mu;
static void offer(int a, int b, int g, double f, const P& p) {
  lock_guard<mutex> k(mu);
  for (g = min(g, GM); g > 0; g--) if (f < best[a][b][g].f - 1e-13) best[a][b][g] = {p, f};
}
static void worker(int id, double secs) {
  mt19937_64 r(id * 7919 + 1); uniform_real_distribution<double> U(0, 1); normal_distribution<double> G;
  auto t0 = chrono::steady_clock::now();
  for (long it = 0;; it++) {
    if ((it & 1023) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() > secs) return;
    int a = 2 + r() % (M - 1), b = 2 + r() % (M - 1), g = 1 + r() % GM; if (U(r) < .6) a = 2 + a / 2, b = 2 + b / 2;
    double tg = best[a][b][g].f - 1e-9; P p; bool fresh = U(r) < .4;
    if (tg > .9999 && U(r) < .7) tg = .5 + .5 * U(r);
    if (fresh) {
      p.w = 1 + (int)(pow(U(r), 1.5) * max(a, b) * 1.2); p.th = U(r) < .7 ? M_PI / 4 : U(r) * M_PI / 4 + 1e-3; p.off = U(r) < .3 ? 0 : G(r) * 2;
      for (auto& h : p.h) { int q = r() % (p.w + 3), z = U(r) < .6 ? q : r() % (p.w + 3); for (int i = 0; i < H; i++) h[i] = i < q ? (int)ceil(z * (1 - (double)i / q)) : 0; }
    } else {
      int c = min(M, max(2, a + (int)(r() % 3) - 1)), d = min(M, max(2, b + (int)(r() % 3) - 1)), e = min(GM, max(1, g + (int)(r() % 3) - 1));
      p = best[c][d][e].p; if (!p.w) continue;
      double sc = pow(10, -10 * U(r));
      if (U(r) < .6) p.th += G(r) * sc * .3;
      if (U(r) < .7) p.off += G(r) * sc;
      if (U(r) < .15) p.w += (int)(r() % 3) - 1;
      for (auto& h : p.h) if (U(r) < .35) for (int t = 1 + r() % 3; t--;) {
        int len = 0; while (len < H && h[len]) len++;
        int i = r() % min(H, len + 1); if (U(r) < .5) { if (h[i] < H) h[i]++; } else if (h[i]) h[i]--;
        for (int j = 1; j < H; j++) h[j] = min(h[j], h[j - 1]);
      }
    }
    if (p.w < 1 || p.w > 40 || p.th < 1e-3 || p.th > M_PI / 4 + 1e-9) continue;
    int got = build(p, a + tg, b + tg, nullptr) - a * b; if (got < g) continue;
    double lo = max(0.0, tg - .3), hi = tg;
    for (int t = 0; t < 42; t++) { double m = (lo + hi) / 2; (build(p, a + m, b + m, nullptr) >= a * b + g ? hi : lo) = m; }
    offer(a, b, got, tg, p); offer(a, b, build(p, a + hi, b + hi, nullptr) - a * b, hi, p);
  }
}
int main(int ac, char** av) {
  vector<thread> T; for (unsigned i = 0; i < thread::hardware_concurrency(); i++) T.emplace_back(worker, i, atof(av[1]));
  for (auto& t : T) t.join();
  FILE* o = fopen(av[2], "w"); int cnt = 0;
  for (int g = 1; g <= GM; g++) for (int a = 2; a <= M; a++) for (int b = 2; b <= M; b++) {
    auto& e = best[a][b][g]; if (e.f > .9999) continue;
    if (best[a - 1][b][g].f <= e.f + 1e-9 || best[a][b - 1][g].f <= e.f + 1e-9 || (g < GM && best[a][b][g + 1].f <= e.f + 1e-9)) continue;
    vector<Sq> q; build(e.p, a + e.f, b + e.f, &q); if ((int)q.size() != a * b + g) continue;
    fprintf(o, "C %d %d %d %.15g\n", a, b, g, e.f); cnt++;
    for (auto& s : q) fprintf(o, "%.15g %.15g %.15g ", s.x, s.y, s.a);
    fputs("\n", o);
  }
  fclose(o); printf("cores %d\n", cnt);
}
