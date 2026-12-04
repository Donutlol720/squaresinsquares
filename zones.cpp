// Library of end zones for two-arm layouts.
//
// An arm is a strip of width W=c-1+f along a wall of the box, filled with flush stacks of c
// tilted squares (c cos t + sin t = W).  Only its ends waste space, so each end is searched
// once as a small problem: basin hopping on the quench engine.
//   far zone    : strip end at a wall
//   corner zone : where the two arms meet in the box corner, around the inner grid
// Build: clang++ -O3 -march=native -ffast-math -std=c++17 -o zones zones.cpp
// Run:   ./zones c f far_secs corner_secs [e] >> zones.txt      (e=1: second arm is c+1 wide)
#include "quench.h"
#include "arms.h"
#include <chrono>
#include <map>
#include <mutex>
#include <thread>

int main(int ac, char** av) {
  int c = atoi(av[1]); double f = atof(av[2]), W = c - 1 + f, t = tilt(c, W), tt = tan(t);
  int e2 = ac > 5 ? atoi(av[5]) : 0, c2 = c + e2; double W2 = W + e2, t2 = tilt(c2, W2), u2 = tan(t2);
  mutex mu; map<array<int, 4>, pair<double, vector<Body>>> lib;
  for (int kind = 0; kind < 2; kind++) {                          // 0 far, 1 corner
    double secs = atof(av[3 + kind]); auto t0 = chrono::steady_clock::now();
    auto el = [&] { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    auto work = [&](int id) {
      mt19937_64 r(id * 101 + c * 7 + kind); uniform_real_distribution<double> U(0, 1); normal_distribution<double> G;
      for (int run = id; el() < secs; run++) {
        Sys S; int N, j = 0, sg = 0, up = 0; double d = 0;
        if (!kind) {
          N = max(4, (int)(c * (.28 * c + .9))) + run % c; S.X0 = W; addStack(S, c, W, t, 1, 0, false); S.s = N / W + .8;
          up = (r() % 4) * (c - 1);
        } else {
          j = r() % c; sg = r() % 3; d = j / (c * cos(t)) + e2; up = (c - 1) * (c2 - 1);
          N = up + (int)(.2 * c * c2) + run % (2 * c);
          addStack(S, c, W, t, sg == 1 ? -1 : 1, d, false); addStack(S, c2, W2, t2, sg == 2 ? -1 : 1, 0, true);
          for (int i = 0; i < 7; i++) for (int q = 0; q < 7; q++) if (!i || !q) S.f.push_back({W + i + .5, W2 + q + .5, 0, 0, 0});
          S.s = W + max(.3, (N - W * W2) / (W + W2) + .8 - (d - e2) / 2);
        }
        int s1 = sg == 1 ? -1 : 1, s2 = sg == 2 ? -1 : 1;
        auto inside = [&](const Sys& Z, double x, double y) {
          if (!kind) return y < Z.s + (x - W / 2) * tt;
          return !(x > W && y > W2) && y < Z.s + d + (min(x, W) - W / 2) * tt * s1 && x < Z.s + (min(y, W2) - W2 / 2) * u2 * s2;
        };
        for (int i = 0; i < N; i++) {
          if (i < up) { S.b.push_back({.5 + i % (c - 1) * W / (c - 1), .5 + i / (c - 1) * (kind ? W2 / (c2 - 1) : 1), 0}); continue; }
          double x, y; int tr = 0;
          do x = .5 + U(r) * (S.s + d), y = .5 + U(r) * (S.s + d); while ((!inside(S, x, y) || (!kind && x > W - .5)) && ++tr < 1000);
          S.b.push_back({x, y, U(r) < .6 ? (x > y && kind ? M_PI / 2 - s2 * t2 : s1 * t) : U(r) * 1.57});
        }
        auto relax = [&](Sys& Z) {
          Quench q(Z); q.run(1e-2, 80, 1e-5); q.run(2e-3, 160, 4e-6);
          for (auto& b : Z.b) if (!inside(Z, b.x, b.y)) return 1e9;
          return q.est;
        };
        double cur = relax(S), bb = cur; Sys B = S; int fail = 0, lim = kind ? 2500 : 3000;
        while (el() < secs && fail < lim) {
          Sys Z = S; double z = U(r); int i = r() % N; Body q = S.b[i];
          if (z < .4) {
            double R = .8 + 1.4 * U(r), A = .05 + .4 * U(r);
            for (auto& b : Z.b) if (hypot(b.x - q.x, b.y - q.y) < R) b.x += A * G(r), b.y += A * G(r), b.a += A * G(r);
          } else if (z < .65) {
            double x = .5 + U(r) * (S.s + d - .5), y = .5 + U(r) * (S.s + d - .5); if (!inside(S, x, y)) continue;
            Z.b[i] = {x, y, U(r) < .5 ? 0 : U(r) < .7 ? Z.b[r() % N].a : U(r) * 1.57};
          } else if (z < .85) {
            double a = U(r) < .5 ? 0 : U(r) < .5 ? t : Z.b[r() % N].a, R = U(r) < .5 ? .1 : 1.2;
            for (auto& b : Z.b) if (hypot(b.x - q.x, b.y - q.y) < R) b.a = a;
          } else {                                                // slide one row or column
            double sh = U(r) - .5; bool v = r() & 1;
            for (auto& b : Z.b) if (fabs(v ? b.x - q.x : b.y - q.y) < .55) (v ? b.y : b.x) += sh;
          }
          double e = relax(Z);
          if (e < cur || U(r) < exp((cur - e) / .004)) S = Z, cur = e; else fail++;
          if (e < bb - 1e-5) bb = e, B = Z, fail = 0;
        }
        if (bb > 1e8) continue;
        Quench q(B); double w = 1; for (double P : {1e-3, 1e-4, 1e-5, 1e-6}) w = q.run(P, 4000, P * 1e-4);
        for (auto& b : B.b) if (!inside(B, b.x, b.y)) w = 1;
        if (w > 1e-4) continue;
        lock_guard<mutex> g(mu); auto& e = lib[{kind, N, j, sg}];
        if (e.second.empty() || q.est < e.first) e = {q.est, B.b};
      }
    };
    vector<thread> T; for (unsigned i = 0; i < thread::hardware_concurrency(); i++) T.emplace_back(work, i);
    for (auto& x : T) x.join();
  }
  double lo[2] = {1e9, 1e9};
  auto loss = [&](const auto& e) { int k = e.first[0]; double cc = c * cos(t), s = e.second.first;
    return (k ? cc * (s + e2) + e.first[2] + c2 * cos(t2) * s : cc * s) - e.first[1]; };
  for (auto& e : lib) lo[e.first[0]] = min(lo[e.first[0]], loss(e));
  fprintf(stderr, "c=%d f=%.3f best loss far %.4f corner %.4f (total %.3f) entries %zu\n", c, f, lo[0], lo[1], 2 * lo[0] + lo[1], lib.size());
  for (auto& e : lib) if (loss(e) < lo[e.first[0]] + 2) {
    printf("Z %d %d %.6f %d %d %d %.9f %.5f %d\n", e.first[0], c, f, e.first[1], e.first[2], e.first[3], e.second.first, loss(e), e2);
    for (auto& b : e.second.second) printf("%.9f %.9f %.9f ", b.x, b.y, b.a);
    puts("");
  }
}
