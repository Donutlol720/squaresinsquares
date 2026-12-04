// Build two-arm layouts from the zone library and squeeze them, for every n where it may help.
// Build: clang++ -O3 -march=native -ffast-math -std=c++17 -o assemble assemble.cpp
// Run:   ./assemble zones.txt sides.csv out.csv tries [nmin nmax]     (sides.csv: "n,side" to beat)
#include "quench.h"
#include "arms.h"
#include <atomic>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>

struct Zone { int kind, c, N, j, sg, e; double f, len, loss; vector<Body> b; };
static vector<Zone> Z;
struct Plan { double f, d; const Zone *k, *a, *b; int s1, s2; };     // corner, far ends, stacks per arm

// Length of a zone carried from its own f to another f, keeping its loss.
static double len(const Zone& z, double cc, double cc2 = 0) { return z.kind ? (z.loss + z.N - z.j - cc * z.e) / (cc + cc2) : (z.loss + z.N) / cc; }
// Per-arm tilt data at a given f (arm 0 is c wide, arm 1 is c+e wide).
struct Arm { int c; double W, t, pi, cc; Arm(int c, double f) : c(c), W(c - 1 + f), t(tilt(c, W)), pi(1 / cos(t)), cc(c * cos(t)) {} };

// Smallest f at which the plan's two arms fit in a box of side m+f (zones keep their loss).
static double fit(const Plan& p, int m) {
  int c = p.k->c; double lo = .5, hi = 1.0;
  auto ok = [&](double f) {
    Arm A(c, f), B(c + p.k->e, f); double l = len(*p.k, A.cc, B.cc);
    return l + p.k->e + p.k->j / A.cc + p.s1 * A.pi + len(*p.a, A.cc) <= m + f + .004 && l + p.s2 * B.pi + len(*p.b, B.cc) <= m + f + .004;
  };
  if (!ok(hi)) return 9;
  for (int i = 0; i < 18; i++) { double x = (lo + hi) / 2; (ok(x) ? hi : lo) = x; }
  return hi;
}

int main(int ac, char** av) {
  ifstream in(av[1]); string l; vector<double> cur(1001, 0);
  while (getline(in, l)) if (l[0] == 'Z') {
    istringstream s(l); char q; Zone z; s >> q >> z.kind >> z.c >> z.f >> z.N >> z.j >> z.sg >> z.len >> z.loss; if (!(s >> z.e)) z.e = 0;
    getline(in, l); istringstream t(l); Body b; while (t >> b.x >> b.y >> b.a) z.b.push_back(b);
    if ((int)z.b.size() == z.N) Z.push_back(z);
  }
  ifstream si(av[2]); int n; char ch; double v; while (si >> n >> ch >> v) cur[n] = v;
  int tries = atoi(av[4]), n0 = ac > 5 ? atoi(av[5]) : 60, n1 = ac > 6 ? atoi(av[6]) : 1000;
  // Enumerate plans: for each n keep the most promising ones.
  vector<vector<Plan>> plans(1001); mutex mu; atomic<int> next{6};
  auto enumerate = [&] {
    for (int m; (m = next++) <= 31;) {
      vector<vector<Plan>> loc(1001);
      for (int c = 4; c <= 10; c++) for (int e = 0; e < 2; e++) {
        vector<const Zone*> K, F, F2;
        for (auto& z : Z) { if (z.kind && z.c == c && z.e == e) K.push_back(&z); if (!z.kind && z.c == c) F.push_back(&z); if (!z.kind && z.c == c + e) F2.push_back(&z); }
        if (m < 2 * c - 1) continue;
        for (auto k : K) for (auto a : F) for (auto b : F2) {
          if (fabs(k->f - a->f) > .08 || fabs(k->f - b->f) > .08) continue;
          if (!k->j && a > b && !k->sg && !e) continue;
          // stacks that fit at a trial f, then exact f
          for (double f0 : {.65, .75, .85, .93, .98}) {
            Arm A(c, f0), B(c + e, f0); double q = len(*k, A.cc, B.cc);
            int s1 = floor((m + f0 - q - e - k->j / A.cc - len(*a, A.cc)) / A.pi + .02), s2 = floor((m + f0 - q - len(*b, B.cc)) / B.pi + .02);
            if (s1 < 1 || s2 < 1) continue;
            int N = (m - c + 1) * (m - c - e + 1) + k->N + a->N + b->N + c * s1 + (c + e) * s2;
            if (N < n0 || N > n1 || N <= m * m) continue;
            Plan p{0, 0, k, a, b, s1, s2}; p.f = fit(p, m);
            if (p.f > 2 || m + p.f > cur[N] + .012) continue;
            auto& L = loc[N]; bool dup = false;
            for (auto& o : L) if (o.k == k && o.a == a && o.b == b && o.s1 == s1 && o.s2 == s2) dup = true;
            if (dup) continue;
            L.push_back(p); sort(L.begin(), L.end(), [](const Plan& x, const Plan& y) { return x.f < y.f; });
            if ((int)L.size() > tries) L.pop_back();
          }
        }
      }
      lock_guard<mutex> g(mu);
      for (int i = 0; i <= 1000; i++) for (auto& p : loc[i]) p.d = m, plans[i].push_back(p);
    }
  };
  vector<thread> T; unsigned nt = thread::hardware_concurrency();
  for (unsigned i = 0; i < nt; i++) T.emplace_back(enumerate);
  for (auto& x : T) x.join();
  T.clear();
  vector<vector<Body>> out(1001); atomic<int> job{n1}; atomic<long> done{0}; int won = 0; double gain = 0;
  auto work = [&] {
    for (int n; (n = job--) >= n0;) {
      double best = cur[n]; vector<Body> bb;
      for (auto& p : plans[n]) {
        int m = p.d, e = p.k->e, g = m - p.k->c + 1, h = g - e; double f = p.f, L = m + f; Arm R[2] = {Arm(p.k->c, f), Arm(p.k->c + e, f)};
        Sys S; S.X0 = S.Y0 = 0; S.Xv = S.Yv = 1; S.s = L;
        // Everything below is in corner coordinates (box corner at the origin), flipped at the end.
        auto put = [&](double x, double y, double a, bool arm2) { if (arm2) swap(x, y), a = M_PI / 2 - a; S.b.push_back({L - x, L - y, a}); };
        double W0 = p.k->c - 1 + p.k->f, l0 = len(*p.k, R[0].cc, R[1].cc);
        for (auto& b : p.k->b) put(b.x * R[0].W / W0, b.y * R[1].W / (W0 + e), b.a, false);
        int sg[2] = {p.k->sg == 1 ? -1 : 1, p.k->sg == 2 ? -1 : 1};
        for (int arm = 0; arm < 2; arm++) {
          const Zone& F = arm ? *p.b : *p.a; int s = arm ? p.s2 : p.s1, c = R[arm].c; double W = R[arm].W, t = R[arm].t, cc = R[arm].cc;
          double y0 = l0 + (arm ? 0 : e + p.k->j / cc), y1 = L - len(F, cc), st = (y1 - y0) / s;
          for (int i = 0; i < s; i++) for (int q = 0; q < c; q++) {
            double u = q + .5 - c / 2.0;
            put(W / 2 + u * cos(t), y0 + (i + .5) * st + sg[arm] * u * sin(t), sg[arm] * t, arm);
          }
          double Wf = c - 1 + F.f;                        // far zone: face has slope +t seen from its wall
          for (auto& b : F.b) {
            double x = b.x * W / Wf, y = L - b.y, a = -b.a;   // half flip: slope becomes -t
            if (sg[arm] > 0) x = W - x, a = -a;
            put(x, y, a, arm);
          }
        }
        for (int i = 0; i < g; i++) for (int j = 0; j < h; j++) if (i >= g - 2 || j >= h - 2) S.f.push_back({i + .5, j + .5, 0, 0, 0});
        if ((int)S.b.size() + g * h != n) { fprintf(stderr, "count %d\n", n); continue; }
        Quench q(S); q.run(3e-2, 300, 1e-5); q.run(3e-3, 1500, 1e-7);
        if (q.est > best + .003) continue;
        double w = 1; for (double P : {1e-3, 1e-4, 1e-5}) w = q.run(P, 4000, P * 1e-4);
        if (q.est > best - 1e-5) continue;
        for (double P : {1e-6, 1e-7, 1e-8}) w = q.run(P, 8000, P * 1e-4);
        bool bad = w > 1e-6; for (auto& b : S.b) if (b.x < g - .4 && b.y < h - .4) bad = true;
        if (bad || S.s > best) continue;
        best = S.s; bb = S.b;
        for (int i = 0; i < g; i++) for (int j = 0; j < h; j++) bb.push_back({i + .5, j + .5, 0});
      }
      lock_guard<mutex> k(mu);
      if (!bb.empty()) { won++; gain += (cur[n] - best) / sqrt((double)n); out[n] = bb; }
    }
  };
  for (unsigned i = 0; i < nt; i++) T.emplace_back(work);
  for (auto& x : T) x.join();
  printf("improved %d sizes, score gain %.5f\n", won, gain);
  FILE* o = fopen(av[3], "w"); long id = 0; fprintf(o, "id,n,square_id,x,y,angle\n");
  for (n = 1; n <= 1000; n++) { int i = 0; for (auto& b : out[n]) fprintf(o, "%ld,%d,%d,%.17g,%.17g,%.17g\n", id++, n, i++, b.x * (1 + 3e-7), b.y * (1 + 3e-7), b.a); }
  fclose(o);
}
