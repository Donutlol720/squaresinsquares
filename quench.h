// Squeezing engine: movable unit squares + fixed/moving obstacles + one scalar s that
// controls the container.  Minimises  P*s + sum(penetration^2)  with L-BFGS for P -> 0.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
using namespace std;

struct Body { double x, y, a; };
struct Fixed { double x, y, a, vx, vy; };          // sits at (x+s*vx, y+s*vy)
struct Sys {
  vector<Body> b; vector<Fixed> f; double s = 0;
  double X0 = 1e9, Xv = 0, Y0 = 1e9, Yv = 0;       // walls: 0<=x<=X0+s*Xv, 0<=y<=Y0+s*Yv
};

// Overlap energy of two unit squares, 0 when separate.  For each of the 4 candidate faces,
// E_f = sum of squared depths of the other square's corners behind that face; the pair energy
// is the harmonic combination 1/sum(1/E_f): zero as soon as one face separates, and smooth
// through flat face-to-face contact.  g = d/d(dx,dy,a,b).
static inline double pen(double dx, double dy, double ca, double sa, double cb, double sb, double* g) {
  double C = ca * cb + sa * sb, S = sb * ca - cb * sa;           // cos, sin of b-a
  double p[4] = {dx * ca + dy * sa, -dx * sa + dy * ca, dx * cb + dy * sb, -dx * sb + dy * cb};
  double r = .5 + .5 * (fabs(C) + fabs(S));
  for (double q : p) if (fabs(q) >= r) return 0;
  double E[4], G[4][4], inv = 0;
  for (int k = 0; k < 4; k++) {
    double sg = p[k] > 0 ? 1 : -1, c = k < 2 ? ca : cb, s = k < 2 ? sa : sb;
    double ux = sg * (k & 1 ? -s : c), uy = sg * (k & 1 ? c : s), q = fabs(p[k]), e = 0, e1 = 0, eo = 0;
    double S2 = k < 2 ? S : -S;                                  // other angle minus this one
    for (int m = 0; m < 4; m++) {                                // corners of the other square
      double o = (m & 1 ? .5 : -.5) * C + (m & 2 ? .5 : -.5) * S2, t = (m & 1 ? -.5 : .5) * S2 + (m & 2 ? .5 : -.5) * C;
      double d = .5 - q - o; if (d > 0) e += d * d, e1 += 2 * d, eo += 2 * d * t;   // t = d(o)/d(relative angle)
    }
    double dq = -dx * uy + dy * ux;                              // dq/d(axis angle)
    E[k] = e; G[k][0] = -e1 * ux; G[k][1] = -e1 * uy;
    double own = -e1 * dq + eo, oth = -eo;
    G[k][2] = k < 2 ? own : oth; G[k][3] = k < 2 ? oth : own; inv += 1 / e;
  }
  double e = 1 / inv; g[0] = g[1] = g[2] = g[3] = 0;
  for (int k = 0; k < 4; k++) { double w = e * e / (E[k] * E[k]); for (int j = 0; j < 4; j++) g[j] += w * G[k][j]; }
  return e;
}

struct Quench {                                  // est: s extrapolated to zero overlap
  Sys& S; int n; double P = 0, est = 0; int its = 0, why = 0; vector<pair<int, int>> prs; vector<double> ref, cs, sn, fc, fs;
  Quench(Sys& s) : S(s), n(s.b.size()), cs(n), sn(n) { for (auto& q : s.f) fc.push_back(cos(q.a)), fs.push_back(sin(q.a)); }
  void neigh(const vector<double>& v) {                          // pairs within reach + skin
    const double R2 = 1.75 * 1.75; prs.clear(); ref = v; int m = n + S.f.size();
    vector<array<double, 3>> q(m);
    for (int i = 0; i < n; i++) q[i] = {v[3 * i], v[3 * i + 1], (double)i};
    for (int j = 0; j < (int)S.f.size(); j++) q[n + j] = {S.f[j].x + v[3 * n] * S.f[j].vx, S.f[j].y + v[3 * n] * S.f[j].vy, (double)(n + j)};
    sort(q.begin(), q.end());
    for (int i = 0; i < m; i++) for (int j = i + 1; j < m && q[j][0] - q[i][0] < 1.75; j++) {
      double dx = q[j][0] - q[i][0], dy = q[j][1] - q[i][1]; int a = q[i][2], b = q[j][2];
      if (dx * dx + dy * dy < R2 && (a < n || b < n)) prs.push_back({min(a, b), max(a, b)});
    }
  }
  double eval(const vector<double>& v, vector<double>& g, double* worst = nullptr) {
    double mv = fabs(v[3 * n] - ref[3 * n]);
    for (int i = 0; i < n; i++) mv = max(mv, max(fabs(v[3 * i] - ref[3 * i]), fabs(v[3 * i + 1] - ref[3 * i + 1])));
    if (mv > .11) neigh(v);
    fill(g.begin(), g.end(), 0); double s = v[3 * n], E = P * s, w = 0, gs = P, h[4];
    for (int i = 0; i < n; i++) cs[i] = cos(v[3 * i + 2]), sn[i] = sin(v[3 * i + 2]);
    for (auto& pr : prs) {
      int i = pr.first, j = pr.second; double X, Y, A;
      const Fixed* F = nullptr;
      if (j < n) X = v[3 * j], Y = v[3 * j + 1], A = v[3 * j + 2];
      else F = &S.f[j - n], X = F->x + s * F->vx, Y = F->y + s * F->vy, A = F->a;
      double dx = X - v[3 * i], dy = Y - v[3 * i + 1];
      if (dx * dx + dy * dy >= 2) continue;
      double d = pen(dx, dy, cs[i], sn[i], F ? fc[j - n] : cs[j], F ? fs[j - n] : sn[j], h);
      if (d <= 0) continue;
      E += d; w = max(w, d);
      g[3 * i] -= h[0]; g[3 * i + 1] -= h[1]; g[3 * i + 2] += h[2];
      if (!F) g[3 * j] += h[0], g[3 * j + 1] += h[1], g[3 * j + 2] += h[3];
      else gs += h[0] * F->vx + h[1] * F->vy;
    }
    double XX = S.X0 + s * S.Xv, YY = S.Y0 + s * S.Yv;
    for (int i = 0; i < n; i++) {
      double x = v[3 * i], y = v[3 * i + 1];
      if (x > .71 && y > .71 && x < XX - .71 && y < YY - .71) continue;
      for (int m = 0; m < 4; m++) {
        double p = m & 1 ? .5 : -.5, q = m & 2 ? .5 : -.5, ox = p * cs[i] - q * sn[i], oy = p * sn[i] + q * cs[i];
        double d[4] = {-x - ox, -y - oy, x + ox - XX, y + oy - YY};
        for (int k = 0; k < 4; k++) if (d[k] > 0) {
          E += d[k] * d[k]; w = max(w, d[k] * d[k]); double z = 2 * d[k] * (k < 2 ? -1 : 1);
          g[3 * i + (k & 1)] += z; g[3 * i + 2] += z * (k & 1 ? ox : -oy);
          if (k == 2) gs -= z * S.Xv; if (k == 3) gs -= z * S.Yv;
        }
      }
    }
    g[3 * n] = gs; if (worst) *worst = sqrt(w);
    return E;
  }
  double run(double press, int iters, double tol) {              // returns worst penetration
    P = press; int D = 3 * n + 1; const int M = 12;
    vector<double> v(D), g(D), d(D), v2(D), g2(D), sv[M], yv[M]; double rho[M], al[M];
    for (int i = 0; i < n; i++) v[3 * i] = S.b[i].x, v[3 * i + 1] = S.b[i].y, v[3 * i + 2] = S.b[i].a;
    v[3 * n] = S.s; neigh(v);
    double w = 0, E = eval(v, g, &w); int cnt = 0;
    for (int it = 0; it < iters; it++) {
      double gn = 0; for (double q : g) gn = max(gn, fabs(q));
      its = it; if (gn < tol) { why = 1; break; }
      d = g;
      for (int k = cnt - 1; k >= max(0, cnt - M); k--) { int q = k % M; double z = 0; for (int i = 0; i < D; i++) z += sv[q][i] * d[i]; al[q] = z * rho[q]; for (int i = 0; i < D; i++) d[i] -= al[q] * yv[q][i]; }
      double sc = .25;
      if (cnt) { int q = (cnt - 1) % M; double yy = 0; for (double z : yv[q]) yy += z * z; sc = 1 / (rho[q] * yy); }
      for (auto& q : d) q *= sc;
      for (int k = max(0, cnt - M); k < cnt; k++) { int q = k % M; double z = 0; for (int i = 0; i < D; i++) z += yv[q][i] * d[i]; z = al[q] - z * rho[q]; for (int i = 0; i < D; i++) d[i] += z * sv[q][i]; }
      double gd = 0, mx = 0; for (int i = 0; i < D; i++) gd -= g[i] * d[i], mx = max(mx, fabs(d[i]));
      if (gd >= 0) { cnt = 0; d = g; gd = 0; mx = 0; for (auto& q : d) q *= .25; for (int i = 0; i < D; i++) gd -= g[i] * d[i], mx = max(mx, fabs(d[i])); }
      double st = mx > .1 ? .1 / mx : 1, E2 = 0; bool ok = false;
      for (int ls = 0; ls < 25; ls++, st *= .4) {
        for (int i = 0; i < D; i++) v2[i] = v[i] - st * d[i];
        E2 = eval(v2, g2, &w);
        if (E2 <= E + 1e-4 * st * gd) { ok = true; break; }
      }
      if (!ok) { if (!cnt) { why = 2; break; } cnt = 0; continue; }
      int q = cnt % M; sv[q].resize(D); yv[q].resize(D); double sy = 0;
      for (int i = 0; i < D; i++) sv[q][i] = v2[i] - v[i], yv[q][i] = g2[i] - g[i], sy += sv[q][i] * yv[q][i];
      if (sy > 1e-30) rho[q] = 1 / sy, cnt++;
      swap(v, v2); swap(g, g2); E = E2;
    }
    E = eval(v, g, &w); est = v[3 * n] + 2 * (E - P * v[3 * n]) / P;
    for (int i = 0; i < n; i++) S.b[i] = {v[3 * i], v[3 * i + 1], v[3 * i + 2]};
    S.s = v[3 * n];
    return w;
  }
};
