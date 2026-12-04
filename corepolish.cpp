// Squeeze and shake every small rectangular core: minimise f for a*b+g squares in (a+f) x (b+f).
// Build: clang++ -O3 -march=native -ffast-math -std=c++17 -o corepolish corepolish.cpp
// Run:   ./corepolish in.txt out.txt core_seconds max_area
#include "quench.h"
#include <atomic>
#include <chrono>
#include <mutex>
#include <thread>
struct Core { int a, b, g; double f; vector<Body> q; };
int main(int ac, char** av) {
  double secs = atof(av[3]); int area = atoi(av[4]); vector<Core> C; Core c;
  FILE* in = fopen(av[1], "r");
  while (fscanf(in, " C %d %d %d %lf", &c.a, &c.b, &c.g, &c.f) == 4) {
    c.q.resize(c.a * c.b + c.g); for (auto& s : c.q) if (fscanf(in, "%lf %lf %lf", &s.x, &s.y, &s.a) != 3) return 1;
    C.push_back(c);
  }
  fclose(in);
  atomic<int> job{0}; mutex mu; int won = 0; double sum = 0; long hops = 0; FILE* o = fopen(av[2], "w");
  auto work = [&] {
    for (int z; (z = job++) < (int)C.size();) {
      Core& c = C[z]; if (c.a * c.b > area) continue;
      Sys S; S.X0 = c.a; S.Y0 = c.b; S.Xv = S.Yv = 1; S.s = c.f; S.b = c.q; int M = S.b.size();
      mt19937_64 r(z + 5); uniform_real_distribution<double> U(0, 1); normal_distribution<double> G;
      auto relax = [&](Sys& Z, double cut) { Quench q(Z); q.run(8e-3, 200, 2e-6); if (q.est > cut) return q.est; q.run(1e-3, 600, 2e-7); return q.est; };
      auto fine = [&](Sys& Z) { Quench q(Z); double w = 1; for (double P : {1e-4, 1e-5, 1e-6, 1e-7, 1e-8}) w = q.run(P, 6000, P * 1e-4); return w < 3e-8 ? Z.s : 1e9; };
      Sys B = S; double best = c.f; { Sys Z = S; relax(Z, 9); double e = fine(Z); if (e < best - 1e-7) best = e, B = Z; }
      for (auto& d : C) if (d.a == c.a && d.b == c.b && d.g == c.g + 1 && d.f < best + .06)   // start from g+1, drop one square
        for (int i = 0; i < (int)d.q.size(); i++) {
          Sys Z = S; Z.b = d.q; Z.s = d.f; Z.b.erase(Z.b.begin() + i);
          if (relax(Z, best + .002) < best - 1e-6) { double v = fine(Z); if (v < best - 1e-7) best = v, B = Z; }
        }
      S = B; double cur = best; long h = 0; auto t0 = chrono::steady_clock::now();
      while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < secs) {
        Sys Z = S; int i = r() % M; Body q = S.b[i]; double z = U(r), R = .8 + 1.6 * U(r), a = .03 + .4 * U(r);
        auto shake = [&](double X, double Y) { for (auto& b : Z.b) if (hypot(b.x - X, b.y - Y) < R) b.x += a * G(r), b.y += a * G(r), b.a += a * G(r); };
        if (z < .5) shake(q.x, q.y);
        else if (z < .8) {
          double X = .5 + U(r) * (c.a + S.s - 1), Y = .5 + U(r) * (c.b + S.s - 1);
          Z.b[i] = {X, Y, S.b[r() % M].a}; if (U(r) < .6) shake(X, Y);
        } else { double v = U(r) < .4 ? 0 : S.b[r() % M].a; for (auto& b : Z.b) if (hypot(b.x - q.x, b.y - q.y) < R - .7) b.a = v; }
        double e = relax(Z, cur + .006); h++;
        if (e < cur + 5e-4 * -log(U(r))) {
          S = Z; cur = e;
          if (e < best - 1e-6) { double v = fine(Z); if (v < best - 1e-7) best = v, B = Z; else cur = max(cur, best), S = B; }
        }
      }
      lock_guard<mutex> g(mu); hops += h; if (best > c.f - 1e-6) continue;
      won++; sum += c.f - best; fprintf(o, "C %d %d %d %.15g\n", c.a, c.b, c.g, best + 2e-8);
      for (auto& s : B.b) fprintf(o, "%.15g %.15g %.15g ", s.x, s.y, s.a);
      fputs("\n", o);
    }
  };
  vector<thread> T; for (unsigned i = 0; i < thread::hardware_concurrency(); i++) T.emplace_back(work);
  for (auto& x : T) x.join();
  fclose(o); printf("hops %ld, improved %d cores, mean f drop %.5f\n", hops, won, won ? sum / won : 0);
}
