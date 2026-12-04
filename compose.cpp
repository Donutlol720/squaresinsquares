// Chain packings diagonally.  A packing with g squares more than the a x b grid in a box
// (a+f) x (b+f) is a "core" of gain g.  Two cores in opposite corners of a bigger box touch in an
// f x f corner; the other two rectangles have whole sides and fill with grid squares, so gains add:
//   gain(a1+a2, b1+b2+1) >= g1+g2      (one extra grid row frees the shared corner)
//   gain(a1+a2, b1+b2)   >= g1+g2-k    (or drop the k squares that block it; often k is 0 or 1)
// Build: clang++ -O3 -std=c++17 -o compose compose.cpp     Run: ./compose out.csv best.csv [more.csv | cores.txt ...]
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <map>
#include <mutex>
#include <thread>
#include <vector>
using namespace std;
struct Sq { double x, y, a; };
struct Core { int a, b, g, k; double f; vector<Sq> q; };       // k blockers of the top-right f x f corner
const double E = 1e-6;
static double half(double a) { return .5 * (fabs(cos(a)) + fabs(sin(a))); }
static bool blocks(const Sq& s, double X, double Y) {          // does s reach into x>X, y>Y ?
  double c = cos(s.a), z = sin(s.a); // clip square polygon against the quadrant
  vector<pair<double, double>> p, o;
  for (int i = 0; i < 4; i++) { double u = (i == 0 || i == 3) ? -.5 : .5, v = i < 2 ? -.5 : .5; p.push_back({s.x + u * c - v * z, s.y + u * z + v * c}); }
  for (int ax = 0; ax < 2; ax++) {
    o.clear(); auto d = [&](pair<double, double> q) { return ax ? q.second - Y - E : q.first - X - E; };
    for (size_t i = 0; i < p.size(); i++) { auto A = p[i], B = p[(i + 1) % p.size()]; double da = d(A), db = d(B);
      if (da > 0) o.push_back(A); if ((da > 0) != (db > 0)) { double t = da / (da - db); o.push_back({A.first + t * (B.first - A.first), A.second + t * (B.second - A.second)}); } }
    p = o; if (p.empty()) return false;
  }
  return true;
}
static Core turn(const Core& c, int mode) {                    // bit0 mirror x, bit1 mirror y, bit2 transpose
  Core r = c;
  for (auto& s : r.q) {
    if (mode & 1) s.x = c.a + c.f - s.x, s.a = -s.a;
    if (mode & 2) s.y = c.b + c.f - s.y, s.a = -s.a;
    if (mode & 4) swap(s.x, s.y), s.a = M_PI / 2 - s.a;
  }
  if (mode & 4) swap(r.a, r.b);
  return r;
}
static void strip(Core& c) {                                   // remove outer rows that are plain grid
  for (bool go = true; go;) {
    go = false;
    for (int s = 0; s < 4 && !go; s++) {                       // work on the bottom row of a turned copy
      Core t = turn(c, s == 0 ? 0 : s == 1 ? 2 : s == 2 ? 4 : 5); int low = 0, flat = 0;
      for (auto& q : t.q) if (q.y - half(q.a) < 1 - E) { low++; if (fabs(q.y - .5) < E && half(q.a) < .5 + E) flat++; }
      if (low == flat && low >= t.a && t.b > 2) {
        if (low > t.a) continue;
        vector<Sq> k; for (auto& q : t.q) if (q.y > 1) k.push_back({q.x, q.y - 1, q.a});
        t.q = k; t.b--; c = t; go = true;
      }
    }
  }
}
struct Cell { int g = 0, op = 0, i = -1, a = 0, b = 0; };       // op 1 core, 2 add column, 3 add row, 4..6 chain

int main(int ac, char** av) {
  vector<double> best(1001, 0); vector<Core> lib; long nc = 0;
  auto add = [&](const Core& c) {
    for (int m = 0; m < 8; m++) {
      Core t = turn(c, m); t.k = 0; for (auto& s : t.q) t.k += blocks(s, t.a, t.b);
      bool dom = false; for (auto& o : lib) if (o.a <= t.a && o.b <= t.b && o.g >= t.g && o.k <= t.k && o.f <= t.f + 1e-9) { dom = true; break; }
      if (!dom) lib.push_back(t);
    }
  };
  for (int fi = 2; fi < ac; fi++) {
    vector<vector<Sq>> in(1001); FILE* f = fopen(av[fi], "r"); char line[512]; if (!f || !fgets(line, 512, f)) continue;
    long id; int n, q; Sq b; while (fscanf(f, "%ld,%d,%d,%lf,%lf,%lf", &id, &n, &q, &b.x, &b.y, &b.a) == 6) in[n].push_back(b);
    fclose(f);
    for (n = 2; n <= 1000; n++) {
      if ((int)in[n].size() != n) continue;
      double x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
      for (auto& s : in[n]) { double h = half(s.a); x0 = min(x0, s.x - h); x1 = max(x1, s.x + h); y0 = min(y0, s.y - h); y1 = max(y1, s.y + h); }
      double L = max(x1 - x0, y1 - y0); if (fi == 2) best[n] = L;
      Core c; c.a = c.b = (int)(L + 1e-6); c.f = L - c.a; c.g = n - c.a * c.a;
      if (c.g <= 0 || c.f < 1e-5 || L > best[n] + .02) continue;
      c.q = in[n]; for (auto& s : c.q) s.x -= x0, s.y -= y0;
      strip(c); if ((int)c.q.size() != c.a * c.b + c.g) continue;
      add(c);
      nc++;
    }
  }
  for (int fi = 3; fi < ac; fi++) {                             // rectangular cores
    FILE* f = fopen(av[fi], "r"); Core c; if (!f || fgetc(f) != 'C') { if (f) fclose(f); continue; } rewind(f);
    while (fscanf(f, " C %d %d %d %lf", &c.a, &c.b, &c.g, &c.f) == 4) {
      c.q.resize(c.a * c.b + c.g); for (auto& s : c.q) if (fscanf(f, "%lf %lf %lf", &s.x, &s.y, &s.a) != 3) return 1;
      add(c);
    }
    fclose(f);
  }
  vector<double> fs; for (auto& c : lib) fs.push_back(c.f);
  sort(fs.begin(), fs.end()); fs.erase(unique(fs.begin(), fs.end(), [](double a, double b) { return b - a < 1e-7; }), fs.end());
  for (auto& f : fs) f += 1e-7;                                 // values grouped above share the top one
  fprintf(stderr, "packings %ld, cores %zu, f values %zu\n", nc, lib.size(), fs.size());
  vector<vector<Sq>> out(1001); vector<double> was = best; mutex mu; atomic<int> job{0};
  auto work = [&] {
    for (int z; (z = job++) < (int)fs.size();) {
      double f = fs[z]; vector<int> use; Cell T[33][33];
      for (int i = 0; i < (int)lib.size(); i++) if (lib[i].f <= f) {  // keep undominated cores at this f
        auto& c = lib[i]; bool dom = false;
        for (int j : use) { auto& o = lib[j]; if (o.a <= c.a && o.b <= c.b && o.g >= c.g && o.k <= c.k) { dom = true; break; } }
        if (!dom) use.push_back(i);
      }
      for (int a = 1; a <= 31; a++) for (int b = 1; b <= 31; b++) {
        Cell& t = T[a][b]; auto up = [&](int g, int op, int i, int pa, int pb) { if (g > t.g) t = {g, op, i, pa, pb}; };
        up(T[a - 1][b].g, 2, -1, a - 1, b); up(T[a][b - 1].g, 3, -1, a, b - 1);
        for (int i : use) { auto& c = lib[i];
          if (c.a == a && c.b == b) up(c.g, 1, i, 0, 0);
          if (c.a < a && c.b < b) up(c.g - c.k + T[a - c.a][b - c.b].g, 4, i, a - c.a, b - c.b);
          if (c.a < a && c.b + 1 < b) up(c.g + T[a - c.a][b - c.b - 1].g, 5, i, a - c.a, b - c.b - 1);
          if (c.a + 1 < a && c.b < b) up(c.g + T[a - c.a - 1][b - c.b].g, 6, i, a - c.a - 1, b - c.b);
        }
      }
      for (int m = 2; m <= 31; m++) {
        int n = min(1000, m * m + T[m][m].g); if (T[m][m].g <= 0 || m + f > best[n] - 1e-6) continue;
        vector<Sq> o; double ox = 0, oy = 0; int a = m, b = m;   // rebuild
        while (true) {
          Cell t = T[a][b]; auto grid = [&](double X, double Y, int w, int h) { for (int i = 0; i < w; i++) for (int j = 0; j < h; j++) o.push_back({X + i + .5, Y + j + .5, 0}); };
          if (!t.op) { grid(ox, oy, a, b); break; }
          if (t.op == 2) { grid(ox, oy, 1, b); ox++; a--; continue; }
          if (t.op == 3) { grid(ox, oy, a, 1); oy++; b--; continue; }
          auto& c = lib[t.i]; int ca = c.a + (t.op == 6), cb = c.b + (t.op == 5);
          for (auto& s : c.q) if (t.op != 4 || !blocks(s, c.a, c.b)) o.push_back({s.x + ox, s.y + oy, s.a});
          if (t.op == 1) break;
          if (t.op == 5) grid(ox, oy + c.b + f, c.a, 1);
          if (t.op == 6) grid(ox + c.a + f, oy, 1, c.b);
          grid(ox, oy + cb + f, ca, b - cb); grid(ox + ca + f, oy, a - ca, cb);
          ox += ca; oy += cb; a = t.a; b = t.b;
        }
        if ((int)o.size() < n) { fprintf(stderr, "short %d %zu\n", n, o.size()); continue; }
        lock_guard<mutex> g(mu);
        for (int q = n; q > 1 && m + f < best[q] - 1e-6; q--) best[q] = m + f, out[q].assign(o.begin(), o.begin() + q);
      }
    }
  };
  vector<thread> T; for (unsigned i = 0; i < thread::hardware_concurrency(); i++) T.emplace_back(work);
  for (auto& t : T) t.join();
  int won = 0; double gain = 0, mid = 0;
  for (int n = 2; n <= 1000; n++) if (!out[n].empty()) { won++; double d = (was[n] - best[n]) / sqrt((double)n); gain += d; if (n > 100 && n < 485) mid += d; }
  printf("improved %d sizes, predicted gain %.5f (n 101-484: %.5f)\n", won, gain, mid);
  FILE* o = fopen(av[1], "w"); long id = 0; fprintf(o, "id,n,square_id,x,y,angle\n"); const double D = 1 + 1e-7;
  for (int n = 1; n <= 1000; n++) { int i = 0; for (auto& s : out[n]) fprintf(o, "%ld,%d,%d,%.17g,%.17g,%.17g\n", id++, n, i++, s.x * D, s.y * D, s.a); }
  fclose(o);
}
