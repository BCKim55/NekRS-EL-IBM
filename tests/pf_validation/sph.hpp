// Minimal weakly compressible SPH with pairwise-force surface tension
// (Tartakovsky & Meakin 2005; quartic profile and calibration sigma = 30.96 s of
// Whebell et al. 2024), for comparison with the DEM parcel model in pfval.cpp.
//   density   : continuity equation, rho0 initial (no free-surface deficiency)
//   pressure  : p = c0^2 (rho - rho0)
//   viscosity : Morris et al. 1997 laminar term, dynamic viscosity mu
//   kernel    : Wendland C2, support 2h, h = hfac dx
//   cohesion  : F_i = sum_j s H f(r/H) e_ij, H = 4 dx (zero crossing at 1.1 dx), s = sigma/30.96
//   time      : symplectic (kick-drift-kick), dt from acoustic, viscous, force and capillary limits
#pragma once
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <functional>

struct SPH {
  double dx, rho0, c0, mu, sigma, hfac = 1.3, Hpf = 4.0, scal = 30.96; // scal: sigma_eff / s of the pair force
  std::array<double, 3> g{};                     // body acceleration
  std::function<void(SPH &)> constrain;          // applied after each drift (walls)
  std::function<void(SPH &)> force;              // adds external accelerations to a
  double h, m, s, H, cutoff;
  int n = 0;
  double t = 0;
  std::vector<double> x, v, rho, drho, a, p;
  std::array<bool, 3> per{};
  std::array<double, 3> lo{}, L{};

  void setup()
  {
    h = hfac * dx;
    m = rho0 * dx * dx * dx;
    H = Hpf * dx;
    s = sigma / scal;
    cutoff = std::max(2 * h, H);
  }
  void add(double a0, double a1, double a2)
  {
    x.insert(x.end(), {a0, a1, a2});
    v.insert(v.end(), {0, 0, 0});
    rho.push_back(rho0);
    n++;
  }
  static double fq(double t)
  {
    const double A = -23.5;
    return 1 + A * t * t - 2 * (2 + A) * t * t * t + (3 + A) * t * t * t * t;
  }
  double gradW(double r) const // dW/dr, Wendland C2 3D, support 2h
  {
    const double q = r / h;
    if (q >= 2) return 0;
    const double ad = 21.0 / (16.0 * M_PI * h * h * h);
    return ad * (-5.0 * q * std::pow(1 - 0.5 * q, 3)) / h;
  }
  void wrap()
  {
    for (int i = 0; i < n; i++)
      for (int k = 0; k < 3; k++)
        if (per[k]) {
          double &q = x[3 * i + k];
          q = lo[k] + std::fmod(std::fmod(q - lo[k], L[k]) + L[k], L[k]);
        }
  }
  template <class F> void pairs(F fn) // cell list over all neighbour pairs (i, j), both orders
  {
    std::array<double, 3> blo, cs;
    std::array<int, 3> nc;
    for (int k = 0; k < 3; k++) {
      if (per[k]) {
        nc[k] = std::max(3, int(L[k] / cutoff));
        cs[k] = L[k] / nc[k];
        blo[k] = lo[k];
      } else {
        double mn = 1e30, mx = -1e30;
        for (int i = 0; i < n; i++) mn = std::min(mn, x[3 * i + k]), mx = std::max(mx, x[3 * i + k]);
        blo[k] = mn - 1e-12;
        cs[k] = cutoff;
        nc[k] = int((mx - blo[k]) / cutoff) + 1;
      }
    }
    const long nct = long(nc[0]) * nc[1] * nc[2];
    std::vector<int> cell(n), start(nct + 1, 0), idx(n);
    for (int i = 0; i < n; i++) {
      int c[3];
      for (int k = 0; k < 3; k++) c[k] = std::min(std::max(int((x[3 * i + k] - blo[k]) / cs[k]), 0), nc[k] - 1);
      cell[i] = (c[2] * nc[1] + c[1]) * nc[0] + c[0];
      start[cell[i] + 1]++;
    }
    for (long c = 0; c < nct; c++) start[c + 1] += start[c];
    std::vector<int> fill(start.begin(), start.end() - 1);
    for (int i = 0; i < n; i++) idx[fill[cell[i]]++] = i;
    const double cut2 = cutoff * cutoff;
#pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < n; i++) {
      int ci = cell[i], c[3] = {ci % nc[0], (ci / nc[0]) % nc[1], ci / (nc[0] * nc[1])};
      for (int dz = -1; dz <= 1; dz++)
        for (int dy = -1; dy <= 1; dy++)
          for (int dxx = -1; dxx <= 1; dxx++) {
            int cc[3] = {c[0] + dxx, c[1] + dy, c[2] + dz};
            bool skip = false;
            for (int k = 0; k < 3; k++)
              if (cc[k] < 0 || cc[k] >= nc[k]) {
                if (per[k]) cc[k] = (cc[k] + nc[k]) % nc[k];
                else skip = true;
              }
            if (skip) continue;
            long cj = (long(cc[2]) * nc[1] + cc[1]) * nc[0] + cc[0];
            for (int q = start[cj]; q < start[cj + 1]; q++) {
              int j = idx[q];
              if (j == i) continue;
              double d[3], r2 = 0;
              for (int k = 0; k < 3; k++) {
                d[k] = x[3 * i + k] - x[3 * j + k];
                if (per[k]) d[k] -= L[k] * std::nearbyint(d[k] / L[k]);
                r2 += d[k] * d[k];
              }
              if (r2 < cut2 && r2 > 0) fn(i, j, d, std::sqrt(r2));
            }
          }
    }
  }
  // density rate (dens) and/or acceleration (acc) at the current x, v, rho
  void rates(bool dens = true, bool acc = true)
  {
    if (acc) a.assign(3 * n, 0.0);
    if (dens) drho.assign(n, 0.0);
    p.resize(n);
    for (int i = 0; i < n; i++) p[i] = c0 * c0 * (rho[i] - rho0);
    pairs([&](int i, int j, const double *d, double r) {
      double vij[3] = {v[3 * i] - v[3 * j], v[3 * i + 1] - v[3 * j + 1], v[3 * i + 2] - v[3 * j + 2]};
      const double gw = gradW(r); // dW/dr; grad_i W = gw d / r
      if (dens) drho[i] += m * gw * (vij[0] * d[0] + vij[1] * d[1] + vij[2] * d[2]) / r;
      if (!acc) return;
      const double pr = -m * (p[i] / (rho[i] * rho[i]) + p[j] / (rho[j] * rho[j])) * gw / r;
      const double vis = m * 2 * mu / (rho[i] * rho[j]) * gw * r / (r * r + 0.01 * h * h); // Morris 1997
      double fpf = 0;
      if (r < H) fpf = s * H * fq(r / H) / m / r; // along d (repulsive for f > 0)
      for (int k = 0; k < 3; k++) a[3 * i + k] += pr * d[k] + vis * vij[k] + fpf * d[k];
    });
    if (acc)
      for (int i = 0; i < n; i++)
        for (int k = 0; k < 3; k++) a[3 * i + k] += g[k];
    if (acc && force) force(*this);
  }
  double dtmax() const
  {
    double amax = 1e-30;
    for (int i = 0; i < 3 * n; i += 3) amax = std::max(amax, std::sqrt(a[i] * a[i] + a[i + 1] * a[i + 1] + a[i + 2] * a[i + 2]));
    // acoustic, viscous, force, and capillary-wave (Brackbill 1992) limits
    const double dtcap = 0.25 * std::sqrt(rho0 * dx * dx * dx / (2 * M_PI * sigma));
    return std::min({0.25 * h / c0, 0.125 * h * h * rho0 / mu, 0.25 * std::sqrt(h / amax), dtcap});
  }
  // kick-drift-kick; rho is advanced with x (its rate is a velocity divergence),
  // from the drifted positions and the half-step velocities
  void step(double dt)
  {
    for (int i = 0; i < 3 * n; i++) v[i] += 0.5 * dt * a[i];
    for (int i = 0; i < 3 * n; i++) x[i] += dt * v[i];
    wrap();
    if (constrain) constrain(*this);
    rates(true, false);
    for (int i = 0; i < n; i++) rho[i] += dt * drho[i];
    rates(false, true);
    for (int i = 0; i < 3 * n; i++) v[i] += 0.5 * dt * a[i];
    t += dt;
  }
};
