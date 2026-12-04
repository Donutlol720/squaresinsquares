// Improve an existing submission: free the squares of each layout, squeeze, and shake small
// regions (basin hopping).  Grid squares far from any tilted one stay locked to their corner.
// Build: clang++ -O3 -march=native -ffast-math -std=c++17 -o polish polish.cpp
// Run:   ./polish in.csv out.csv core_seconds_per_size [nmin nmax]      (writes improved sizes only)
#include "quench.h"
#include <atomic>
#include <chrono>
#include <mutex>
#include <thread>

int main(int ac, char** av) {
  double secs = atof(av[3]); int n0 = ac > 4 ? atoi(av[4]) : 5, n1 = ac > 5 ? atoi(av[5]) : 1000;
  vector<vector<Body>> in(1001), out(1001);
  FILE* f = fopen(av[1], "r"); char line[512]; if (!fgets(line, 512, f)) return 1;
  long id; int n, q; Body b; while (fscanf(f, "%ld,%d,%d,%lf,%lf,%lf", &id, &n, &q, &b.x, &b.y, &b.a) == 6) in[n].push_back(b);
  fclose(f);
  auto off = [](double a) { a = fmod(fabs(a), M_PI / 2); return min(a, M_PI / 2 - a); };
  mutex mu; atomic<int> job{n1}; int won = 0; double gain = 0; long hops = 0;
  auto work = [&] {
    for (int n; (n = job--) >= n0;) {
      auto& A = in[n]; if ((int)A.size() != n) continue;
      double x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9, L; vector<char> tilted(n), lock(n, 1);
      for (int i = 0; i < n; i++) {
        double h = .5 * (fabs(cos(A[i].a)) + fabs(sin(A[i].a))); tilted[i] = off(A[i].a) > 1e-7;
        x0 = min(x0, A[i].x - h); x1 = max(x1, A[i].x + h); y0 = min(y0, A[i].y - h); y1 = max(y1, A[i].y + h);
      }
      L = max(x1 - x0, y1 - y0); int nt = 0; for (char t : tilted) nt += t;
      if (!nt || L > ceil(sqrt((double)n) - 1e-9) - 1e-9) continue;
      Sys S; S.X0 = S.Y0 = 0; S.Xv = S.Yv = 1; S.s = L; vector<Body> keep; vector<array<int, 2>> anc;
      for (int i = 0; i < n; i++) {
        double x = A[i].x - x0, y = A[i].y - y0; int ax = -1, ay = -1;
        auto near = [](double v) { return fabs(v - floor(v) - .5) < 1e-5; };
        if (near(x)) ax = 0; else if (near(L - x)) ax = 1;
        if (near(y)) ay = 0; else if (near(L - y)) ay = 1;
        bool lk = !tilted[i] && ax >= 0 && ay >= 0;
        for (int j = 0; j < n && lk; j++) if (tilted[j] && hypot(A[j].x - A[i].x, A[j].y - A[i].y) < 2.3) lk = false;
        if (!lk) { S.b.push_back({x, y, A[i].a}); continue; }
        S.f.push_back({ax ? round(x - L - .5) + .5 : floor(x) + .5, ay ? round(y - L - .5) + .5 : floor(y) + .5, 0, (double)ax, (double)ay});
      }
      int M = S.b.size(); mt19937_64 r(n * 31 + (long)(L * 1e9)); uniform_real_distribution<double> U(0, 1); normal_distribution<double> G;
      auto relax = [&](Sys& Z, double cut) { Quench q(Z); q.run(5e-3, 250, 1e-6); if (q.est > cut) return q.est; q.run(1e-3, 600, 2e-7); return q.est; };
      auto fine = [&](Sys& Z) { Quench q(Z); double w = 1; for (double P : {1e-4, 1e-5, 1e-6, 1e-7, 1e-8}) w = q.run(P, 6000, P * 1e-4); return w < 1e-6 ? Z.s : 1e9; };
      Sys B = S; double best = L; { Sys Z = S; relax(Z, 1e9); double e = fine(Z); if (e < best - 1e-9) best = e, B = Z; }
      S = B; double cur = best; long h = 0; auto t0 = chrono::steady_clock::now();
      while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < secs) {
        Sys Z = S; int i = r() % M; Body q = S.b[i]; double z = U(r), R = .8 + 1.5 * U(r), a = .03 + .35 * U(r);
        auto shake = [&](double X, double Y) { for (auto& b : Z.b) if (hypot(b.x - X, b.y - Y) < R) b.x += a * G(r), b.y += a * G(r), b.a += a * G(r); };
        if (z < .5) shake(q.x, q.y);
        else if (z < .8) {                                        // move a square a little way off, into a random spot
          double X = q.x + 2.5 * G(r), Y = q.y + 2.5 * G(r); if (X < .5 || Y < .5 || X > L - .5 || Y > L - .5) continue;
          Z.b[i] = {X, Y, S.b[r() % M].a}; if (U(r) < .5) shake(X, Y);
        } else { double v = U(r) < .4 ? 0 : S.b[r() % M].a; for (auto& b : Z.b) if (hypot(b.x - q.x, b.y - q.y) < R - .7) b.a = v; }
        double e = relax(Z, cur + .004); h++;
        if (e < cur + 2e-4 * -log(U(r))) {
          S = Z; cur = e;
          if (e < best - 1e-6) { double v = fine(Z); if (v < best - 1e-8) best = v, B = Z; else cur = max(cur, best), S = B; }
        }
      }
      lock_guard<mutex> g(mu); hops += h;
      if (best < L - 1e-8) {
        won++; gain += (L - best) / sqrt((double)n); out[n] = B.b;
        for (auto& k : B.f) out[n].push_back({k.x + best * k.vx, k.y + best * k.vy, 0});
      }
    }
  };
  vector<thread> T; for (unsigned i = 0; i < thread::hardware_concurrency(); i++) T.emplace_back(work);
  for (auto& x : T) x.join();
  printf("hops %ld, improved %d sizes, score gain %.6f\n", hops, won, gain);
  FILE* o = fopen(av[2], "w"); id = 0; fprintf(o, "id,n,square_id,x,y,angle\n");
  for (n = 1; n <= 1000; n++) { int i = 0; for (auto& b : out[n]) fprintf(o, "%ld,%d,%d,%.17g,%.17g,%.17g\n", id++, n, i++, b.x * (1 + 6e-8), b.y * (1 + 6e-8), b.a); }
  fclose(o);
}
