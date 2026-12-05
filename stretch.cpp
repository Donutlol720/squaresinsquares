// Carry good layouts to other sizes: cut a packing open along one column and one row, insert (or
// remove) one unit of width and height, add or drop squares to hit the target n, then squeeze.
// Build: clang++ -O3 -march=native -ffast-math -std=c++17 -o stretch stretch.cpp
// Run:   ./stretch in.csv out.csv targets.txt secs_per_target [max_step]   (writes improved sizes only)
#include "quench.h"
#include <atomic>
#include <chrono>
#include <mutex>
#include <set>
#include <thread>

typedef vector<Body> Pack;
static double offAxis(double a) { a = fmod(fabs(a), M_PI / 2); return min(a, M_PI / 2 - a); }

// Shift everything past the cut by dir; duplicate (dir=+1) or remove (dir=-1) the unit-wide strip.
static Pack cut(const Pack& p, int axis, double c, int dir) {
  Pack o; o.reserve(p.size() + 40);
  for (Body b : p) {
    double v = axis ? b.y : b.x; Body m = b; (axis ? m.y : m.x) += dir;
    if (dir > 0) { if (v <= c + 1) o.push_back(b); if (v > c) o.push_back(m); }
    else { if (v <= c) o.push_back(b); else if (v > c + 1) o.push_back(m); }
  }
  return o;
}
// overlap energy per square
static double energy(const Pack& p, double L, vector<double>* each = nullptr) {
  int n = p.size(); vector<pair<double, int>> q(n); vector<double> c(n), s(n); double E = 0, h[4];
  for (int i = 0; i < n; i++) q[i] = {p[i].x, i}, c[i] = cos(p[i].a), s[i] = sin(p[i].a);
  sort(q.begin(), q.end()); if (each) each->assign(n, 0);
  for (int u = 0; u < n; u++) for (int v = u + 1; v < n && q[v].first - q[u].first < 1.42; v++) {
    int i = q[u].second, j = q[v].second; double dx = p[j].x - p[i].x, dy = p[j].y - p[i].y;
    if (dx * dx + dy * dy >= 2) continue;
    double d = dx * dx + dy * dy < 1e-12 ? 1 : pen(dx, dy, c[i], s[i], c[j], s[j], h);
    if (!(d > 0)) continue;
    E += d; if (each) (*each)[i] += d, (*each)[j] += d;
  }
  return E;
}
// Lock grid squares that are anchored to two walls and away from everything tilted or overlapping.
static Sys build(const Pack& A, double L) {
  Sys S; S.X0 = S.Y0 = 0; S.Xv = S.Yv = 1; S.s = L; int n = A.size(); vector<double> e; energy(A, L, &e);
  vector<char> hot(n); for (int i = 0; i < n; i++) hot[i] = offAxis(A[i].a) > 1e-6 || e[i] > 1e-7;
  for (int i = 0; i < n; i++) {
    int ax = -1, ay = -1; auto near = [](double v) { return fabs(v - floor(v) - .5) < 2e-5; };
    if (near(A[i].x)) ax = 0; else if (near(L - A[i].x)) ax = 1;
    if (near(A[i].y)) ay = 0; else if (near(L - A[i].y)) ay = 1;
    bool lk = !hot[i] && ax >= 0 && ay >= 0;
    for (int j = 0; j < n && lk; j++) if (hot[j] && hypot(A[j].x - A[i].x, A[j].y - A[i].y) < 2.3) lk = false;
    if (!lk) { S.b.push_back(A[i]); continue; }
    S.f.push_back({ax ? round(A[i].x - L - .5) + .5 : floor(A[i].x) + .5, ay ? round(A[i].y - L - .5) + .5 : floor(A[i].y) + .5, 0, (double)ax, (double)ay});
  }
  return S;
}

static const double DIL = 1 + 6e-8;                              // spacing applied when writing
// Whole layout (locked squares too), exactly as it will be written: inside the box, no overlaps.
static bool valid(const Sys& S, double L) {
  Pack p = S.b; for (auto& k : S.f) p.push_back({k.x + L * k.vx, k.y + L * k.vy, 0});
  int n = p.size(); vector<double> c(n), s(n);
  for (int i = 0; i < n; i++) {
    c[i] = cos(p[i].a); s[i] = sin(p[i].a); double h = .5 * (fabs(c[i]) + fabs(s[i]));
    if (min(p[i].x, p[i].y) - h < -1e-6 || max(p[i].x, p[i].y) + h > L + 1e-6) return false;
    p[i].x *= DIL; p[i].y *= DIL;
  }
  for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
    double dx = p[j].x - p[i].x, dy = p[j].y - p[i].y; if (dx * dx + dy * dy > 2.1) continue;
    double r = .5 + .5 * (fabs(c[i] * c[j] + s[i] * s[j]) + fabs(c[i] * s[j] - s[i] * c[j]));
    double g = max(max(fabs(dx * c[i] + dy * s[i]), fabs(dy * c[i] - dx * s[i])), max(fabs(dx * c[j] + dy * s[j]), fabs(dy * c[j] - dx * s[j])));
    if (g - r < 1e-11) return false;
  }
  return true;
}

int main(int ac, char** av) {
  double secs = atof(av[4]); int maxStep = ac > 5 ? atoi(av[5]) : 2;
  vector<Pack> in(1001), out(1001); vector<double> side(1001, 1e9);
  FILE* f = fopen(av[1], "r"); char line[512]; if (!fgets(line, 512, f)) return 1;
  long id; int n, q; Body b; while (fscanf(f, "%ld,%d,%d,%lf,%lf,%lf", &id, &n, &q, &b.x, &b.y, &b.a) == 6) in[n].push_back(b);
  fclose(f);
  for (n = 1; n <= 1000; n++) {
    double x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
    for (auto& b : in[n]) { double h = .5 * (fabs(cos(b.a)) + fabs(sin(b.a))); x0 = min(x0, b.x - h); x1 = max(x1, b.x + h); y0 = min(y0, b.y - h); y1 = max(y1, b.y + h); }
    for (auto& b : in[n]) b.x -= x0, b.y -= y0;
    side[n] = max(x1 - x0, y1 - y0);
  }
  vector<int> T; f = fopen(av[3], "r"); while (fscanf(f, "%d", &n) == 1) T.push_back(n); fclose(f);
  sort(T.rbegin(), T.rend());
  mutex mu; atomic<int> job{0}; int won = 0; double gain = 0; long tries = 0;
  auto work = [&] {
    for (int t; (t = job++) < (int)T.size();) {
      int N = T[t]; double L0 = side[N], best = L0; Sys B; mt19937_64 r(N * 77 + 5); uniform_real_distribution<double> U(0, 1);
      struct Cand { double score; int src, st, dn; double cx, cy; }; vector<Cand> C;
      for (int st = -maxStep; st <= maxStep; st++) for (int m = 5; m <= 1000; m++) {
        double L = side[m] + st; if (L > L0 + .03 || L < L0 - .12 || (!st && m == N)) continue;
        if (fabs(side[m] - ceil(sqrt((double)m) - 1e-9)) < 1e-6) continue;
        if (abs(m + (st ? (int)(st * (2 * side[m] + st)) : 0) - N) > 6) continue;
        if (!st) { C.push_back({(L - L0) * 8 + .25 * max(0, N - m), m, 0, N - m, 0, 0}); continue; }
        int dir = st > 0 ? 1 : -1, steps = abs(st);
        // rank cuts along each axis by the overlap they create
        vector<pair<double, double>> cx, cy;
        for (double c = .25; c < side[m] - 1.2; c += .5) for (int ax = 0; ax < 2; ax++) {
          Pack p = cut(in[m], ax, c, dir); double def = side[m] - (dir > 0 ? (double)p.size() - m : m - (double)p.size()) * dir;
          (ax ? cy : cx).push_back({energy(p, 0) + .02 * def, c});
        }
        sort(cx.begin(), cx.end()); sort(cy.begin(), cy.end());
        for (int i = 0; i < 6 && i < (int)cx.size(); i++) for (int j = 0; j < 6 && j < (int)cy.size(); j++) {
          Pack p = in[m];
          for (int k = 0; k < steps; k++) p = cut(p, 0, cx[i].second, dir), p = cut(p, 1, cy[j].second, dir);
          int d = N - (int)p.size(); if (d > 2 || d < -4) continue;
          C.push_back({energy(p, 0) + (L - L0) * 8 + .25 * max(0, d), m, st, d, cx[i].second, cy[j].second});
        }
      }
      sort(C.begin(), C.end(), [](const Cand& a, const Cand& b) { return a.score < b.score; });
      auto t0 = chrono::steady_clock::now(); long h = 0; 
      auto left = [&] { return chrono::duration<double>(chrono::steady_clock::now() - t0).count() < secs; };
      auto fine = [&](Sys& Z) { Quench q(Z); double w = 1; for (double P : {1e-4, 1e-5, 1e-6, 1e-7, 1e-8}) w = q.run(P, 6000, P * 1e-4); return w < 1e-6 ? Z.s : 1e9; };
      for (int pass = 0; left() && C.size(); pass++) for (size_t ci = 0; ci < C.size() && left(); ci++) {
        if (pass && U(r) > 8. / (8 + ci)) continue;
        auto& c = C[ci]; Pack p = in[c.src]; int dir = c.st > 0 ? 1 : -1;
        for (int k = 0; k < abs(c.st); k++) p = cut(p, 0, c.cx, dir), p = cut(p, 1, c.cy, dir);
        double L = side[c.src] + c.st; bool in0 = true;
        for (auto& b : p) if (min(b.x, b.y) < .3 || max(b.x, b.y) > L - .3) in0 = false;
        if (!in0) continue;
        while ((int)p.size() > N) {                              // drop the most overlapped (or a random tilted) square
          vector<double> e; energy(p, L, &e); int w = 0;
          for (int i = 0; i < (int)p.size(); i++) { e[i] += (offAxis(p[i].a) > 1e-6 ? 3e-3 + .03 * U(r) * (pass > 0) : 0); if (e[i] > e[w]) w = i; }
          p.erase(p.begin() + w);
        }
        while ((int)p.size() < N) {                              // put new squares in the emptiest spots found
          Body bb{0, 0, 0}; double be = 1e9;
          for (int k = 0; k < 400; k++) {
            Body z = p[r() % p.size()]; z.x += 2 * U(r) - 1; z.y += 2 * U(r) - 1;
            if (z.x < .5 || z.y < .5 || z.x > L - .5 || z.y > L - .5) continue;
            double e = 0, g[4]; for (auto& o : p) { double dx = o.x - z.x, dy = o.y - z.y; if (dx * dx + dy * dy < 2) e += pen(dx, dy, cos(z.a), sin(z.a), cos(o.a), sin(o.a), g); }
            if (e < be) be = e, bb = z;
          }
          p.push_back(bb);
        }
        Sys Z = build(p, L); if (Z.b.empty()) continue;
        if (pass) for (auto& b : Z.b) b.x += .02 * (U(r) - .5), b.y += .02 * (U(r) - .5), b.a += .02 * (U(r) - .5);
        Quench q(Z); q.run(5e-3, 300, 1e-6); h++; if (q.est > best + .02) continue;
        q.run(1e-3, 800, 2e-7); if (q.est > best + .002) continue;
        Sys Y = Z; double v = fine(Y); if (v < best - 1e-7 && valid(Y, v)) best = v, B = Y;
      }
      lock_guard<mutex> g(mu); tries += h;
      if (best < L0 - 1e-7) {
        won++; gain += (L0 - best) / sqrt((double)N); out[N] = B.b;
        for (auto& k : B.f) out[N].push_back({k.x + best * k.vx, k.y + best * k.vy, 0});
        printf("n %d  %.5f -> %.5f  (cands %zu, tries %ld)\n", N, L0, best, C.size(), h); fflush(stdout);
      }
    }
  };
  vector<thread> W; for (unsigned i = 0; i < thread::hardware_concurrency(); i++) W.emplace_back(work);
  for (auto& x : W) x.join();
  printf("tries %ld, improved %d sizes, score gain %.6f\n", tries, won, gain);
  FILE* o = fopen(av[2], "w"); id = 0; fprintf(o, "id,n,square_id,x,y,angle\n");
  for (n = 1; n <= 1000; n++) { int i = 0; for (auto& b : out[n]) fprintf(o, "%ld,%d,%d,%.17g,%.17g,%.17g\n", id++, n, i++, b.x * DIL, b.y * DIL, b.a); }
  fclose(o);
}
