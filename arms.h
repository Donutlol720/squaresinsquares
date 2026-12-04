#pragma once
#include "quench.h"
// Tilt t of a flush stack of c squares in a strip of width W: c cos t + sin t = W.
static double tilt(int c, double W) {
  double lo = atan(1.0 / c), hi = 1.2;
  for (int i = 0; i < 80; i++) { double m = (lo + hi) / 2; (c * cos(m) + sin(m) > W ? lo : hi) = m; }
  return lo;
}
// Flush stack as moving obstacle; its near face crosses the strip's middle line at s+d.
static void addStack(Sys& S, int c, double W, double t, int sg, double d, bool mirror) {
  for (int i = 0; i < c; i++) {
    double q = i + .5 - c / 2.0, x = W / 2 + q * cos(t), y = d + .5 / cos(t) + sg * q * sin(t);
    if (mirror) S.f.push_back({y, x, M_PI / 2 - sg * t, 1, 0}); else S.f.push_back({x, y, sg * t, 0, 1});
  }
}
