// Particle-only validation driver for the EL parcel cohesion models.
// Calls the production force routine elibm_ContactForce (src/ppiclf_user_elibm.f,
// linked from a case's libppiclF.a) on every neighbour pair; no fluid. Velocity
// Verlet, OpenMP over particles, cell list, optional periodic axes.
//
//   pfval <test> key=value ...      tests: slab sphere drop rp sheet collide cloud chain
//
// Common keys: d rho kn e etat sigma s H icoh srup cohfac vbfrac dt out
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include <omp.h>
#include "sph.hpp"

extern "C" {
void elibm_contactforce_(double *xi, double *vi, double *ri, double *rmi, double *xj, double *vj, double *rj, double *rmj, int *ib,
                         int *ibr, double *f, double *fbr);
void ppiclc_elibm_SetContact(double *kn, double *e, int *ifnb, int *iattach, int *iplanar);
void ppiclc_elibm_SetBridge(double *sigma, double *theta, double *vbfrac, int *iel, int *iibm, int *icoh, double *srup,
                            double *cohfac, double *etat, double *cohs, double *cohh);
}

static std::map<std::string, std::string> kv;
static double num(const std::string &k, double def)
{
  auto it = kv.find(k);
  return it == kv.end() ? def : std::atof(it->second.c_str());
}
static std::string str(const std::string &k, const std::string &def)
{
  auto it = kv.find(k);
  return it == kv.end() ? def : it->second;
}

static const double T0 = 0.27496630476818784; // zero crossing of the quartic

struct Model {
  double d, rho, kn, e, etat, sigma, s, H, srup, cohfac, vbfrac;
  int icoh;
  double cut() const
  {
    if (icoh == 2) return H > 0 ? H : d / T0;
    if (icoh == 1) return d + srup;
    return d + std::cbrt(vbfrac * M_PI / 6 * d * d * d); // Willett, theta 0
  }
  void push() const
  {
    double kn_ = kn, e_ = e, sg = sigma, th = 0, vb = vbfrac, sr = srup, cf = cohfac, et = etat, cs = s, ch = H;
    int ifnb = 1, iat = 0, ipl = 0, iel = 1, iibm = 0, ic = icoh;
    ppiclc_elibm_SetContact(&kn_, &e_, &ifnb, &iat, &ipl);
    ppiclc_elibm_SetBridge(&sg, &th, &vb, &iel, &iibm, &ic, &sr, &cf, &et, &cs, &ch);
  }
};

struct Sim {
  Model M;
  int n = 0;
  double r = 0, m = 0, cut = 0, gamma = 0, t = 0;
  std::vector<double> x, v, f, w; // w: per-particle virial 0.5 sum_j dx_a f_b (9)
  std::array<bool, 3> per{};
  std::array<double, 3> lo{}, L{};

  void init(const Model &mm)
  {
    M = mm;
    r = 0.5 * M.d;
    m = M.rho * M_PI / 6 * M.d * M.d * M.d;
    cut = M.cut();
    M.push();
  }
  void add(double a, double b, double c)
  {
    x.push_back(a), x.push_back(b), x.push_back(c);
    v.push_back(0), v.push_back(0), v.push_back(0);
    n++;
  }
  void wrap()
  {
    for (int i = 0; i < n; i++)
      for (int a = 0; a < 3; a++)
        if (per[a]) {
          double &q = x[3 * i + a];
          q = lo[a] + std::fmod(std::fmod(q - lo[a], L[a]) + L[a], L[a]);
        }
  }
  void forces()
  {
    f.assign(3 * n, 0.0);
    w.assign(9 * n, 0.0);
    std::array<double, 3> blo, cs;
    std::array<int, 3> nc;
    for (int a = 0; a < 3; a++) {
      if (per[a]) {
        nc[a] = std::max(1, int(L[a] / cut));
        if (nc[a] < 3) {
          fprintf(stderr, "periodic length %g < 3 cutoffs %g\n", L[a], 3 * cut);
          std::exit(1);
        }
        cs[a] = L[a] / nc[a];
        blo[a] = lo[a];
      } else {
        double mn = 1e30, mx = -1e30;
        for (int i = 0; i < n; i++) mn = std::min(mn, x[3 * i + a]), mx = std::max(mx, x[3 * i + a]);
        blo[a] = mn - 1e-9;
        cs[a] = cut;
        nc[a] = int((mx - blo[a]) / cut) + 1;
      }
    }
    const long ncell = long(nc[0]) * nc[1] * nc[2];
    std::vector<int> cell(n), start(ncell + 1, 0), idx(n);
    for (int i = 0; i < n; i++) {
      int c[3];
      for (int a = 0; a < 3; a++) {
        c[a] = int((x[3 * i + a] - blo[a]) / cs[a]);
        c[a] = std::min(std::max(c[a], 0), nc[a] - 1);
      }
      cell[i] = (c[2] * nc[1] + c[1]) * nc[0] + c[0];
      start[cell[i] + 1]++;
    }
    for (long c = 0; c < ncell; c++) start[c + 1] += start[c];
    {
      std::vector<int> fill(start.begin(), start.end() - 1);
      for (int i = 0; i < n; i++) idx[fill[cell[i]]++] = i;
    }
    const double cut2 = cut * cut;
#pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < n; i++) {
      int ci = cell[i], c[3] = {ci % nc[0], (ci / nc[0]) % nc[1], ci / (nc[0] * nc[1])};
      double xi[3] = {x[3 * i], x[3 * i + 1], x[3 * i + 2]}, vi[3] = {v[3 * i], v[3 * i + 1], v[3 * i + 2]};
      double ri = r, rj = r, mi = m, mj = m;
      int ib = 0, ibr = 1;
      for (int dz = -1; dz <= 1; dz++)
        for (int dy = -1; dy <= 1; dy++)
          for (int dx = -1; dx <= 1; dx++) {
            int cc[3] = {c[0] + dx, c[1] + dy, c[2] + dz};
            bool skip = false;
            for (int a = 0; a < 3; a++) {
              if (cc[a] < 0 || cc[a] >= nc[a]) {
                if (per[a]) cc[a] = (cc[a] + nc[a]) % nc[a];
                else skip = true;
              }
            }
            if (skip) continue;
            long cj = (long(cc[2]) * nc[1] + cc[1]) * nc[0] + cc[0];
            for (int k = start[cj]; k < start[cj + 1]; k++) {
              int j = idx[k];
              if (j == i) continue;
              double dd[3], r2 = 0;
              for (int a = 0; a < 3; a++) {
                dd[a] = xi[a] - x[3 * j + a];
                if (per[a]) dd[a] -= L[a] * std::nearbyint(dd[a] / L[a]);
                r2 += dd[a] * dd[a];
              }
              if (r2 >= cut2) continue;
              double xj[3] = {xi[0] - dd[0], xi[1] - dd[1], xi[2] - dd[2]};
              double vj[3] = {v[3 * j], v[3 * j + 1], v[3 * j + 2]}, fij[3], fbr[3];
              elibm_contactforce_(xi, vi, &ri, &mi, xj, vj, &rj, &mj, &ib, &ibr, fij, fbr);
              for (int a = 0; a < 3; a++) {
                f[3 * i + a] += fij[a];
                for (int b = 0; b < 3; b++) w[9 * i + 3 * a + b] += 0.5 * dd[a] * fij[b];
              }
            }
          }
    }
  }
  void step(double dt)
  {
    for (int i = 0; i < 3 * n; i++) v[i] += 0.5 * dt * (f[i] / m - gamma * v[i]);
    for (int i = 0; i < 3 * n; i++) x[i] += dt * v[i];
    wrap();
    forces();
    for (int i = 0; i < 3 * n; i++) v[i] += 0.5 * dt * (f[i] / m - gamma * v[i]);
    t += dt;
  }
  void run(double T, double dt) // advance by T
  {
    long ns = std::lround(T / dt);
    for (long s = 0; s < ns; s++) step(dt);
  }
  std::array<double, 3> com() const
  {
    std::array<double, 3> c{};
    for (int i = 0; i < n; i++)
      for (int a = 0; a < 3; a++) c[a] += x[3 * i + a] / n;
    return c;
  }
  std::array<double, 6> gyration() const // xx yy zz xy xz yz about the COM
  {
    auto c = com();
    std::array<double, 6> g{};
    for (int i = 0; i < n; i++) {
      double p[3] = {x[3 * i] - c[0], x[3 * i + 1] - c[1], x[3 * i + 2] - c[2]};
      g[0] += p[0] * p[0], g[1] += p[1] * p[1], g[2] += p[2] * p[2];
      g[3] += p[0] * p[1], g[4] += p[0] * p[2], g[5] += p[1] * p[2];
    }
    for (auto &q : g) q /= n;
    return g;
  }
  double kinetic() const
  {
    double k = 0;
    for (int i = 0; i < 3 * n; i++) k += 0.5 * m * v[i] * v[i];
    return k;
  }
  std::vector<int> clusters(double link) const // union-find, O(n^2) fine for n < 5000
  {
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    std::function<int(int)> find = [&](int a) { return p[a] == a ? a : p[a] = find(p[a]); };
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        double r2 = 0;
        for (int a = 0; a < 3; a++) {
          double dd = x[3 * i + a] - x[3 * j + a];
          if (per[a]) dd -= L[a] * std::nearbyint(dd / L[a]);
          r2 += dd * dd;
        }
        if (r2 < link * link) p[find(i)] = find(j);
      }
    std::map<int, int> sz;
    for (int i = 0; i < n; i++) sz[find(i)]++;
    std::vector<int> out;
    for (auto &q : sz) out.push_back(q.second);
    std::sort(out.rbegin(), out.rend());
    return out;
  }
};

// fcc lattice at nearest-neighbour distance d, points accepted by keep(x, y, z)
template <class F> static void fcc(Sim &S, double d, std::array<double, 3> lo, std::array<double, 3> hi, F keep)
{
  const double a = std::sqrt(2.0) * d;
  const double B[4][3] = {{0, 0, 0}, {0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};
  int n0[3], n1[3];
  for (int k = 0; k < 3; k++) n0[k] = int(std::floor(lo[k] / a)) - 1, n1[k] = int(std::ceil(hi[k] / a)) + 1;
  for (int i = n0[0]; i <= n1[0]; i++)
    for (int j = n0[1]; j <= n1[1]; j++)
      for (int k = n0[2]; k <= n1[2]; k++)
        for (auto &b : B) {
          double p[3] = {(i + b[0]) * a, (j + b[1]) * a, (k + b[2]) * a};
          bool in = true;
          for (int q = 0; q < 3; q++) in = in && p[q] >= lo[q] - 1e-12 && p[q] < hi[q] - 1e-12;
          if (in && keep(p[0], p[1], p[2])) S.add(p[0], p[1], p[2]);
        }
}

static Model model()
{
  Model M;
  M.d = num("d", 25e-6);
  M.rho = num("rho", 1005);
  M.kn = num("kn", 200);
  M.e = num("e", 0.05);
  M.etat = num("etat", 1.0);
  M.sigma = num("sigma", 0.072);
  M.s = num("s", 0.04 * M.sigma);
  M.H = num("H", 0);
  M.icoh = int(num("icoh", 2));
  M.srup = num("srup", M.d);
  M.cohfac = num("cohfac", 1);
  M.vbfrac = num("vbfrac", 0.1);
  return M;
}

static FILE *open_out(const std::string &def)
{
  std::string p = str("out", def);
  FILE *fp = std::fopen(p.c_str(), "w");
  if (!fp) {
    perror(p.c_str());
    std::exit(1);
  }
  return fp;
}

// --- tests -------------------------------------------------------------------

// planar slab periodic in x, y: Kirkwood-Buff surface tension and stress profile
static void test_slab()
{
  Sim S;
  S.init(model());
  const double d = S.M.d, a = std::sqrt(2.0) * d;
  const int nxy = int(num("nxy", std::ceil(3.05 * S.cut / a)));
  const double Lxy = nxy * a, Lz = num("lz", 10) * d;
  S.per = {true, true, false};
  S.lo = {0, 0, 0};
  S.L = {Lxy, Lxy, 0};
  fcc(S, d, {0, 0, 0}, {Lxy, Lxy, Lz}, [](double, double, double) { return true; });
  const double dt = num("dt", 2e-8);
  S.gamma = num("gamma", 2e5);
  S.forces();
  {
    const double tr = num("trelax", 1e-4);
    const int nrep = 10;
    for (int q = 0; q < nrep; q++) {
      S.run(tr / nrep, dt);
      double wzz = 0, fmax = 0;
      for (int i = 0; i < S.n; i++) {
        wzz += S.w[9 * i + 8];
        fmax = std::max(fmax, std::sqrt(S.f[3 * i] * S.f[3 * i] + S.f[3 * i + 1] * S.f[3 * i + 1] + S.f[3 * i + 2] * S.f[3 * i + 2]));
      }
      printf("  relax t %.2e  Ekin %.3e  Wzz/A %.3e  |F|max %.3e N\n", S.t, S.kinetic(), wzz / (Lxy * Lxy), fmax);
    }
  }
  double W[9] = {0};
  for (int i = 0; i < S.n; i++)
    for (int k = 0; k < 9; k++) W[k] += S.w[9 * i + k];
  const double A = Lxy * Lxy;
  const double sig = (W[8] - 0.5 * (W[0] + W[4])) / (2 * A);
  FILE *fp = open_out("slab.csv");
  fprintf(fp, "# n %d  Lxy %.4e  Lz %.4e  sigma_KB %.5e  sigma_KB/sigma %.4f  s/sigma %.4f\n", S.n, Lxy, Lz, sig, sig / S.M.sigma,
          S.M.s / S.M.sigma);
  // stress profile by particle z (bins of d/2)
  double zmin = 1e30, zmax = -1e30;
  for (int i = 0; i < S.n; i++) zmin = std::min(zmin, S.x[3 * i + 2]), zmax = std::max(zmax, S.x[3 * i + 2]);
  const double bz = 0.5 * d;
  const int nb = int((zmax - zmin) / bz) + 1;
  std::vector<double> pn(nb), pt(nb), cnt(nb);
  for (int i = 0; i < S.n; i++) {
    int b = std::min(nb - 1, int((S.x[3 * i + 2] - zmin) / bz));
    pn[b] += S.w[9 * i + 8], pt[b] += 0.5 * (S.w[9 * i + 0] + S.w[9 * i + 4]), cnt[b]++;
  }
  fprintf(fp, "z_over_d,count,P_N,P_T\n");
  for (int b = 0; b < nb; b++)
    fprintf(fp, "%.4f,%g,%.5e,%.5e\n", (b + 0.5) * bz / d, cnt[b], pn[b] / (A * bz), pt[b] / (A * bz));
  fclose(fp);
  printf("slab: n %d  sigma_KB %.4e N/m = %.3f sigma  (s = %.4f sigma, lattice-sum guess 31 s = %.3f sigma)\n", S.n, sig,
         sig / S.M.sigma, S.M.s / S.M.sigma, 30.96 * S.M.s / S.M.sigma);
}

// spheres of radius R: core virial pressure (Laplace)
static void test_sphere()
{
  Model M = model();
  FILE *fp = open_out("sphere.csv");
  fprintf(fp, "R_over_d,n,Rg,R_geo,P_core,core_n\n");
  for (double Rd : {4.0, 6.0, 8.0, 10.0, 12.0}) {
    if (Rd > num("rmax", 12)) break;
    Sim S;
    S.init(M);
    const double d = M.d, R = Rd * d;
    fcc(S, d, {-R - d, -R - d, -R - d}, {R + d, R + d, R + d},
        [&](double x, double y, double z) { return x * x + y * y + z * z <= R * R; });
    S.gamma = num("gamma", 2e5);
    S.forces();
    S.run(num("trelax", 1e-4), num("dt", 2e-8));
    auto c = S.com();
    auto g = S.gyration();
    const double Rg = std::sqrt(g[0] + g[1] + g[2]);
    const double Rgeo = std::sqrt(5.0 / 3.0) * Rg + 0.5 * d; // uniform ball of centres + one radius
    const double Rc = R - S.cut;
    double P = 0;
    int nc = 0;
    for (int i = 0; i < S.n; i++) {
      double rr = 0;
      for (int a = 0; a < 3; a++) rr += (S.x[3 * i + a] - c[a]) * (S.x[3 * i + a] - c[a]);
      if (Rc > 0 && rr < Rc * Rc) P += (S.w[9 * i] + S.w[9 * i + 4] + S.w[9 * i + 8]) / 3, nc++;
    }
    P = Rc > 0 ? P / (4.0 / 3.0 * M_PI * Rc * Rc * Rc) : NAN;
    fprintf(fp, "%.1f,%d,%.5e,%.5e,%.5e,%d\n", Rd, S.n, Rg, Rgeo, P, nc);
    printf("sphere R %.0f d: n %d  P_core %.4e Pa  (2 sigma/R_geo %.4e)\n", Rd, S.n, P, 2 * M.sigma / Rgeo);
    fflush(fp);
  }
  fclose(fp);
}

// l = 2 drop oscillation from a volume-preserving stretch
static void test_drop()
{
  Sim S;
  S.init(model());
  const double d = S.M.d, R = num("R", 6) * d, eps = num("eps", 0.2), dt = num("dt", 2e-8);
  // prolate spheroid carved from the lattice (an affine stretch would overlap the cores)
  const double ax = R * (1 + eps), bx = R / std::sqrt(1 + eps);
  fcc(S, d, {-ax - d, -bx - d, -bx - d}, {ax + d, bx + d, bx + d},
      [&](double x, double y, double z) { return x * x / (ax * ax) + (y * y + z * z) / (bx * bx) <= 1; });
  S.gamma = num("gamma", 2e5);
  S.forces();
  S.run(num("trelax", 5e-6), dt);
  S.gamma = 0;
  for (auto &q : S.v) q = 0;
  S.t = 0;
  S.forces();
  FILE *fp = open_out("drop.csv");
  fprintf(fp, "# n %d R %.4e eps %.3f\nt,Gxx,Gyy,Gzz,Ekin\n", S.n, R, eps);
  const double T = num("tend", 1.5e-3), dto = num("dtout", 2e-6);
  double next = 0;
  while (S.t < T) {
    if (S.t >= next - 1e-15) {
      auto g = S.gyration();
      fprintf(fp, "%.5e,%.6e,%.6e,%.6e,%.5e\n", S.t, g[0], g[1], g[2], S.kinetic());
      next += dto;
    }
    S.step(dt);
  }
  fclose(fp);
  printf("drop: n %d done\n", S.n);
}

// periodic cylinder along z, one wavelength of a radius perturbation (Rayleigh-Plateau)
static void test_rp()
{
  Sim S;
  S.init(model());
  const double d = S.M.d, R = num("R", 4) * d, a = std::sqrt(2.0) * d, dt = num("dt", 2e-8);
  const double kR = num("kR", 0.697), eps = num("eps", 0.1);
  int nz = std::max(1, int(std::lround(2 * M_PI * R / kR / a)));
  double Lz = nz * a;
  while (Lz < 3.05 * S.cut) Lz += a;
  const double k = 2 * M_PI / Lz;
  S.per = {false, false, true};
  S.lo = {0, 0, 0};
  S.L = {0, 0, Lz};
  // perturbed cylinder r < R (1 + eps cos kz) carved from the lattice (no core overlap)
  if (R < 0.75 * d) { // single file: perturb the spacing instead
    const int np = int(std::lround(Lz / d * 0.9));
    for (int i = 0; i < np; i++) {
      double z = i * Lz / np;
      S.add(0, 0, z + eps * d * std::sin(k * z) / (k * d));
    }
  } else {
    fcc(S, d, {-R * (1 + eps) - d, -R * (1 + eps) - d, 0}, {R * (1 + eps) + d, R * (1 + eps) + d, Lz},
        [&](double x, double y, double z) { return std::hypot(x, y) <= R * (1 + eps * std::cos(k * z)); });
  }
  S.gamma = num("gamma", 2e5);
  S.forces();
  S.run(num("trelax", 5e-6), dt);
  S.gamma = 0;
  for (auto &q : S.v) q = 0;
  double Wzz = 0;
  for (int i = 0; i < S.n; i++) Wzz += S.w[9 * i + 8];
  const double T = -Wzz / Lz;
  S.t = 0;
  S.forces();
  FILE *fp = open_out("rp.csv");
  fprintf(fp, "# n %d R %.4e Lz %.4e kR %.4f eps %.3f T_axial %.5e cut %.5e\nt,maxgap,amp,minslab,Ekin\n", S.n, R, Lz, k * R, eps, T,
          S.cut);
  const double tend = num("tend", 2e-3), dto = num("dtout", 5e-6);
  double next = 0, tbreak = -1;
  const int nsl = std::max(8, int(Lz / d));
  while (S.t < tend) {
    if (S.t >= next - 1e-15) {
      std::vector<double> z(S.n);
      std::vector<double> sl(nsl, 0.0);
      double cr = 0, ci = 0;
      for (int i = 0; i < S.n; i++) {
        z[i] = S.x[3 * i + 2];
        double rr = std::hypot(S.x[3 * i], S.x[3 * i + 1]);
        cr += rr * rr * std::cos(k * z[i]), ci += rr * rr * std::sin(k * z[i]);
        sl[std::min(nsl - 1, int(z[i] / Lz * nsl))] += 1;
      }
      std::sort(z.begin(), z.end());
      double gap = z[0] + Lz - z.back();
      for (int i = 1; i < S.n; i++) gap = std::max(gap, z[i] - z[i - 1]);
      double amp = std::hypot(cr, ci) / S.n;
      double mins = *std::min_element(sl.begin(), sl.end());
      fprintf(fp, "%.5e,%.5e,%.5e,%g,%.5e\n", S.t, gap, amp, mins, S.kinetic());
      if (tbreak < 0 && gap > S.cut) tbreak = S.t;
      next += dto;
      if (tbreak > 0 && S.t > tbreak + num("tafter", 1e-4)) break;
    }
    S.step(dt);
  }
  fclose(fp);
  printf("rp: R %.2f d  n %d  kR %.3f  T_axial %.4e N  break %s %.4e s\n", R / d, S.n, k * R, T, tbreak > 0 ? "at" : "none, tend",
         tbreak > 0 ? tbreak : tend);
}

// free sheet: hex monolayer (or nl fcc(111) layers), periodic in y, free edges in x
static void test_sheet()
{
  Sim S;
  S.init(model());
  const double d = S.M.d, sp = num("spacing", 1.0) * d, dt = num("dt", 2e-8);
  const int nl = int(num("layers", 1)), nxw = int(num("width", 80));
  int ny = 2;
  while (ny * sp * std::sqrt(3.0) / 2 < 3.05 * S.cut) ny += 2;
  const double Ly = ny * sp * std::sqrt(3.0) / 2, dzl = std::sqrt(2.0 / 3.0) * sp;
  S.per = {false, true, false};
  S.lo = {0, 0, 0};
  S.L = {0, Ly, 0};
  std::mt19937 rng(7);
  std::normal_distribution<double> jit(0.0, num("jitter", 1e-3) * d);
  for (int l = 0; l < nl; l++) {
    const double sx = (l % 3) * 0.5 * sp, sy = (l % 3) * sp / (2 * std::sqrt(3.0)); // ABC stacking
    for (int j = 0; j < ny; j++)
      for (int i = 0; i < nxw; i++)
        S.add(i * sp + (j % 2) * 0.5 * sp + sx, std::fmod(j * sp * std::sqrt(3.0) / 2 + sy, Ly), l * dzl + jit(rng));
  }
  S.wrap();
  S.forces();
  const double mass_area = S.n * S.m / ((nxw * sp) * Ly);
  const double heff = mass_area / S.M.rho;
  FILE *fp = open_out("sheet.csv");
  fprintf(fp, "# n %d spacing %.3f d layers %d h_eff %.4e  uTC(sigma) %.4f\nt,xmin,xmax,zspread,Ekin\n", S.n, sp / d, nl, heff,
          std::sqrt(2 * S.M.sigma / (S.M.rho * heff)));
  const double tend = num("tend", 3e-4), dto = num("dtout", 2e-6);
  double next = 0;
  while (S.t < tend) {
    if (S.t >= next - 1e-15) {
      double xmn = 1e30, xmx = -1e30, zm = 0, z2 = 0;
      for (int i = 0; i < S.n; i++) {
        xmn = std::min(xmn, S.x[3 * i]), xmx = std::max(xmx, S.x[3 * i]);
        zm += S.x[3 * i + 2] / S.n, z2 += S.x[3 * i + 2] * S.x[3 * i + 2] / S.n;
      }
      fprintf(fp, "%.5e,%.5e,%.5e,%.5e,%.5e\n", S.t, xmn, xmx, std::sqrt(std::max(0.0, z2 - zm * zm)), S.kinetic());
      next += dto;
    }
    S.step(dt);
  }
  fclose(fp);
  printf("sheet: n %d spacing %.2f d layers %d h_eff %.3e m (%.3f d)  u_TC(sigma) %.3f m/s\n", S.n, sp / d, nl, heff, heff / d,
         std::sqrt(2 * S.M.sigma / (S.M.rho * heff)));
}

// head-on collision of two drops of radius R at relative speed U
static void test_collide()
{
  Model M = model();
  const double d = M.d, R = num("R", 3) * d, dt = num("dt", 2e-8);
  FILE *fp = open_out("collide.csv");
  fprintf(fp, "U,We,n,clusters,largest,second\n");
  for (double U : {1.0, 2.0, 4.0, 8.0, 15.0, 25.0}) {
    if (U > num("umax", 25)) break;
    Sim S;
    S.init(M);
    const double off = R + 0.5 * S.cut + 0.6 * d;
    for (int side = -1; side <= 1; side += 2) {
      Sim B;
      B.init(M);
      fcc(B, d, {-R - d, -R - d, -R - d}, {R + d, R + d, R + d},
          [&](double x, double y, double z) { return x * x + y * y + z * z <= R * R; });
      for (int i = 0; i < B.n; i++) {
        S.add(B.x[3 * i] + side * off, B.x[3 * i + 1], B.x[3 * i + 2]);
        S.v[3 * (S.n - 1)] = -side * 0.5 * U;
      }
    }
    S.forces();
    const double tc = std::sqrt(M.rho * R * R * R / M.sigma);
    S.run(2 * (off - R) / U + num("tcap", 6) * tc, dt);
    auto cl = S.clusters(S.cut);
    const double We = M.rho * U * U * 2 * R / M.sigma;
    fprintf(fp, "%.1f,%.1f,%d,%zu,%d,%d\n", U, We, S.n, cl.size(), cl[0], cl.size() > 1 ? cl[1] : 0);
    printf("collide U %.0f m/s We %.0f: %zu clusters (largest %d of %d)\n", U, We, cl.size(), cl[0], S.n);
    fflush(fp);
  }
  fclose(fp);
}

// random cloud collapsing under cohesion: drop or porous aggregate?
static void test_cloud()
{
  Sim S;
  S.init(model());
  const double d = S.M.d, R0 = num("R0", 10) * d, phi0 = num("phi0", 0.2), dt = num("dt", 2e-8);
  const int N = int(phi0 * R0 * R0 * R0 / (0.125 * d * d * d));
  std::mt19937 rng(3);
  std::uniform_real_distribution<double> u(-R0, R0);
  int tries = 0;
  while (S.n < N && tries < 50000000) {
    tries++;
    double p[3] = {u(rng), u(rng), u(rng)};
    if (p[0] * p[0] + p[1] * p[1] + p[2] * p[2] > (R0 - 0.5 * d) * (R0 - 0.5 * d)) continue;
    bool ok = true;
    for (int i = 0; i < S.n && ok; i++) {
      double r2 = 0;
      for (int a = 0; a < 3; a++) r2 += (p[a] - S.x[3 * i + a]) * (p[a] - S.x[3 * i + a]);
      ok = r2 >= d * d;
    }
    if (ok) S.add(p[0], p[1], p[2]);
  }
  S.forces();
  FILE *fp = open_out("cloud.csv");
  fprintf(fp, "# n %d R0 %.3e phi0 %.3f\nt,Rg,phi_geo,aspher,Ekin,coord\n", S.n, R0, phi0);
  const double tend = num("tend", 1e-3), dto = num("dtout", 1e-5);
  double next = 0;
  while (S.t < tend + 1e-15) {
    if (S.t >= next - 1e-15) {
      auto g = S.gyration();
      double tr = g[0] + g[1] + g[2];
      // eigenvalues not needed: asphericity from the deviatoric norm
      double dev = 0;
      for (int a = 0; a < 3; a++) dev += (g[a] - tr / 3) * (g[a] - tr / 3);
      dev += 2 * (g[3] * g[3] + g[4] * g[4] + g[5] * g[5]);
      const double Rgeo = std::sqrt(5.0 / 3.0 * tr) + 0.5 * d;
      const double phi = S.n * M_PI / 6 * d * d * d / (4.0 / 3.0 * M_PI * Rgeo * Rgeo * Rgeo);
      // mean contact number (gap < 0.05 d)
      long nct = 0;
      for (int i = 0; i < S.n; i++)
        for (int j = i + 1; j < S.n; j++) {
          double r2 = 0;
          for (int a = 0; a < 3; a++) r2 += (S.x[3 * i + a] - S.x[3 * j + a]) * (S.x[3 * i + a] - S.x[3 * j + a]);
          if (r2 < 1.05 * 1.05 * d * d) nct++;
        }
      fprintf(fp, "%.5e,%.5e,%.4f,%.4f,%.5e,%.3f\n", S.t, std::sqrt(tr), phi, std::sqrt(1.5 * dev) / tr, S.kinetic(),
              2.0 * nct / S.n);
      next += dto;
    }
    S.step(dt);
  }
  fclose(fp);
  printf("cloud: n %d done\n", S.n);
}


// --- WCSPH reference (sph.hpp) ------------------------------------------------
static SPH sph_setup()
{
  SPH S;
  S.dx = num("dx", 25e-6);
  S.rho0 = num("rho", 1000);
  S.c0 = num("c0", 10);
  S.mu = num("mu", 1e-3);
  S.sigma = num("sigma", 0.072);
  S.hfac = num("hfac", 1.3);
  S.Hpf = num("Hpf", 4.0);
  S.scal = num("scal", 30.96); // 110.5 = measured sigma_eff / s of this implementation (design 7.16)
  S.setup();
  return S;
}
template <class F> static void cubic(SPH &S, std::array<double, 3> lo, std::array<double, 3> hi, F keep)
{
  for (double x = lo[0] + 0.5 * S.dx; x < hi[0]; x += S.dx)
    for (double y = lo[1] + 0.5 * S.dx; y < hi[1]; y += S.dx)
      for (double z = lo[2] + 0.5 * S.dx; z < hi[2]; z += S.dx)
        if (keep(x, y, z)) S.add(x, y, z);
}
static void sph_advance(SPH &S, double tend, double dtout, std::function<void()> out, double damp = 0)
{
  S.rates();
  double next = S.t;
  while (S.t < tend) {
    if (S.t >= next - 1e-15) out(), next += dtout;
    double dt = num("dtfac", 1.0) * S.dtmax();
    if (num("debug", 0) > 0) {
      static long it = 0;
      if (it++ % long(num("debug", 0)) == 0) {
        double vm = 0, am = 0, rmn = 1e30, rmx = -1e30;
        int ia = 0;
        for (int i = 0; i < S.n; i++) {
          vm = std::max(vm, std::sqrt(S.v[3 * i] * S.v[3 * i] + S.v[3 * i + 1] * S.v[3 * i + 1] + S.v[3 * i + 2] * S.v[3 * i + 2]));
          double ai = std::sqrt(S.a[3 * i] * S.a[3 * i] + S.a[3 * i + 1] * S.a[3 * i + 1] + S.a[3 * i + 2] * S.a[3 * i + 2]);
          if (ai > am) am = ai, ia = i;
          rmn = std::min(rmn, S.rho[i]), rmx = std::max(rmx, S.rho[i]);
        }
        fprintf(stderr, "it %ld t %.4e dt %.3e vmax %.3e amax %.3e at (%.3e %.3e %.3e) rho %.1f..%.1f\n", it, S.t, dt, vm, am, S.x[3 * ia],
                S.x[3 * ia + 1], S.x[3 * ia + 2], rmn, rmx);
      }
    }
    if (damp > 0) for (auto &q : S.v) q *= std::exp(-damp * dt);
    S.step(dt);
  }
}
// spheroid oscillation + Laplace pressure of the relaxed sphere
static void test_sph_drop()
{
  SPH S = sph_setup();
  const double R = num("R", 150e-6), eps = num("eps", 0.2);
  const double ax = R * (1 + eps), bx = R / std::sqrt(1 + eps);
  cubic(S, {-ax - S.dx, -bx - S.dx, -bx - S.dx}, {ax + S.dx, bx + S.dx, bx + S.dx},
        [&](double x, double y, double z) { return x * x / (ax * ax) + (y * y + z * z) / (bx * bx) <= 1; });
  FILE *fp = open_out("sph_drop.csv");
  const double Req = std::cbrt(S.n * S.dx * S.dx * S.dx * 3 / (4 * M_PI));
  fprintf(fp, "# n %d R %.4e dx %.3e R/dx %.2f c0 %.1f mu %.2e\nt,Gxx,Gyy,Gzz,p_core\n", S.n, Req, S.dx, Req / S.dx, S.c0, S.mu);
  auto out = [&]() {
    double c[3] = {0, 0, 0};
    for (int i = 0; i < S.n; i++)
      for (int k = 0; k < 3; k++) c[k] += S.x[3 * i + k] / S.n;
    double g[3] = {0, 0, 0}, pc = 0;
    int nc = 0;
    for (int i = 0; i < S.n; i++) {
      double rr = 0;
      for (int k = 0; k < 3; k++) {
        double q = S.x[3 * i + k] - c[k];
        g[k] += q * q / S.n, rr += q * q;
      }
      if (rr < 0.25 * Req * Req) pc += S.c0 * S.c0 * (S.rho[i] - S.rho0), nc++;
    }
    fprintf(fp, "%.5e,%.6e,%.6e,%.6e,%.5e\n", S.t, g[0], g[1], g[2], nc ? pc / nc : NAN);
  };
  sph_advance(S, num("tend", 1.5e-3), num("dtout", 2e-6), out);
  // then damp to rest and read the Laplace pressure
  sph_advance(S, S.t + num("trest", 1.5e-3), num("dtout", 2e-6), out, num("damp", 2e4));
  fclose(fp);
  printf("sph_drop: n %d  R/dx %.1f  2 sigma/R %.1f Pa  done\n", S.n, Req / S.dx, 2 * S.sigma / Req);
}
// perturbed periodic cylinder (Rayleigh-Plateau)
static void test_sph_rp()
{
  SPH S = sph_setup();
  const double R = num("R", 100e-6), kR = num("kR", 0.697), eps = num("eps", 0.1);
  int nz = std::max(1, int(std::lround(2 * M_PI * R / kR / S.dx)));
  double Lz = nz * S.dx;
  while (Lz < 3.05 * S.cutoff) Lz += S.dx;
  const double k = 2 * M_PI / Lz;
  S.per = {false, false, true};
  S.L = {0, 0, Lz};
  cubic(S, {-R * (1 + eps) - S.dx, -R * (1 + eps) - S.dx, 0}, {R * (1 + eps) + S.dx, R * (1 + eps) + S.dx, Lz - 0.25 * S.dx},
        [&](double x, double y, double z) { return std::hypot(x, y) <= R * (1 + eps * std::cos(k * z)); });
  const double Req = std::sqrt(S.n * S.dx * S.dx * S.dx / (M_PI * Lz));
  FILE *fp = open_out("sph_rp.csv");
  fprintf(fp, "# n %d R %.4e dx %.3e R/dx %.2f Lz %.4e kR %.4f eps %.3f c0 %.1f\nt,neck,amp\n", S.n, Req, S.dx, Req / S.dx, Lz, k * Req, eps, S.c0);
  const int nsl = std::max(8, int(std::lround(Lz / S.dx)));
  double tb = -1;
  auto out = [&]() {
    std::vector<double> rmax(nsl, 0.0);
    double cr = 0, ci = 0;
    for (int i = 0; i < S.n; i++) {
      double z = S.x[3 * i + 2], r = std::hypot(S.x[3 * i], S.x[3 * i + 1]);
      int b = std::min(nsl - 1, int(z / Lz * nsl));
      rmax[b] = std::max(rmax[b], r + 0.5 * S.dx);
      cr += r * r * std::cos(k * z), ci += r * r * std::sin(k * z);
    }
    // neck = min over slices of the outer radius; a slice with no particle is a break
    double neck = 1e30;
    for (int b = 0; b < nsl; b++) neck = std::min(neck, rmax[b]);
    if (tb < 0 && neck <= 0.5 * S.dx + 1e-12) tb = S.t;
    fprintf(fp, "%.5e,%.5e,%.5e\n", S.t, neck, std::hypot(cr, ci) / S.n);
  };
  sph_advance(S, num("tend", 2e-3), num("dtout", 5e-6), out);
  fclose(fp);
  printf("sph_rp: n %d  R/dx %.2f  kR %.3f  break %s %.4e s\n", S.n, Req / S.dx, k * Req, tb > 0 ? "at" : "none, tend", tb > 0 ? tb : S.t);
}

static double quantile(std::vector<double> q, double f)
{
  if (q.empty()) return NAN;
  size_t k = std::min(q.size() - 1, size_t(f * (q.size() - 1)));
  std::nth_element(q.begin(), q.begin() + k, q.end());
  return q[k];
}
static void dump_xyz(const SPH &S, const std::string &fn)
{
  FILE *fp = fopen(fn.c_str(), "w");
  fprintf(fp, "x,y,z,vx,vy,vz\n");
  for (int i = 0; i < S.n; i++)
    fprintf(fp, "%.5e,%.5e,%.5e,%.4e,%.4e,%.4e\n", S.x[3 * i], S.x[3 * i + 1], S.x[3 * i + 2], S.v[3 * i], S.v[3 * i + 1], S.v[3 * i + 2]);
  fclose(fp);
}
// Taylor-Culick: flat sheet of thickness h, periodic in y, two free edges in x
static void test_sph_tc()
{
  SPH S = sph_setup();
  const double h = num("h", 4 * S.dx), Lx = num("Lx", 3e-3);
  double Ly = 0;
  while (Ly < 3.05 * S.cutoff) Ly += S.dx;
  S.per = {false, true, false};
  S.lo = {0, 0, 0};
  S.L = {0, Ly, 0};
  cubic(S, {0, 0, 0}, {Lx, Ly - 0.25 * S.dx, h - 0.01 * S.dx}, [](double, double, double) { return true; });
  const double heff = S.n * S.dx * S.dx * S.dx / (Lx * Ly), vtc = std::sqrt(2 * S.sigma / (S.rho0 * heff));
  FILE *fp = open_out("sph_tc.csv");
  fprintf(fp, "# n %d h %.4e h/dx %.2f Lx %.4e Ly %.4e vTC %.4f c0 %.1f scal %.2f\nt,xL,xR\n", S.n, heff, heff / S.dx, Lx, Ly, vtc, S.c0, S.scal);
  auto out = [&]() {
    std::vector<double> q(S.n);
    for (int i = 0; i < S.n; i++) q[i] = S.x[3 * i];
    fprintf(fp, "%.5e,%.6e,%.6e\n", S.t, quantile(q, 0.002), quantile(q, 0.998));
  };
  sph_advance(S, num("tend", 4e-4), num("dtout", 2e-6), out);
  fclose(fp);
  printf("sph_tc: n %d  h/dx %.2f  vTC %.3f m/s  done\n", S.n, heff / S.dx, vtc);
}
// drop impact on a small free-slip disc target (Vernay et al. 2015; Wang & Bourouiba 2018)
static void test_sph_impact()
{
  SPH S = sph_setup();
  const double d0 = num("d0", 3.7e-3), u0 = num("u0", 4.0), rt = 0.5 * d0 / num("eta", 0.6);
  const double R0 = 0.5 * d0, zc = R0 + 1.5 * S.dx;
  S.g = {0, 0, -num("grav", 9.81)};
  cubic(S, {-R0 - S.dx, -R0 - S.dx, zc - R0 - S.dx}, {R0 + S.dx, R0 + S.dx, zc + R0 + S.dx},
        [&](double x, double y, double z) { return x * x + y * y + (z - zc) * (z - zc) <= R0 * R0; });
  for (int i = 0; i < S.n; i++) S.v[3 * i + 2] = -u0;
  const double dv = std::cbrt(6 * S.n * S.dx * S.dx * S.dx / M_PI); // volume-equivalent diameter
  S.constrain = [&](SPH &P) {
    for (int i = 0; i < P.n; i++) {
      double *x = &P.x[3 * i], *v = &P.v[3 * i];
      if (x[2] < 0 && x[2] > -2 * P.dx && x[0] * x[0] + x[1] * x[1] < rt * rt) x[2] = -x[2], v[2] = std::fabs(v[2]);
    }
  };
  const double tau = std::sqrt(S.rho0 * dv * dv * dv / (6 * S.sigma)), We = S.rho0 * u0 * u0 * dv / S.sigma;
  FILE *fp = open_out("sph_impact.csv");
  fprintf(fp, "# n %d d0 %.4e d0/dx %.2f u0 %.3f We %.1f tau %.4e rt %.4e c0 %.1f scal %.2f\nt,T,r50,r90,r99,rmax,zmin\n", S.n, dv, dv / S.dx, u0, We, tau, rt, S.c0, S.scal);
  std::vector<double> snaps = {0.1, 0.2, 0.3, 0.4, 0.6};
  size_t isnap = 0;
  const std::string base = str("out", "sph_impact.csv");
  auto out = [&]() {
    std::vector<double> r(S.n);
    double zmin = 1e30;
    for (int i = 0; i < S.n; i++) r[i] = std::hypot(S.x[3 * i], S.x[3 * i + 1]), zmin = std::min(zmin, S.x[3 * i + 2]);
    fprintf(fp, "%.5e,%.4f,%.5e,%.5e,%.5e,%.5e,%.4e\n", S.t, S.t / tau, quantile(r, 0.5), quantile(r, 0.9), quantile(r, 0.99),
            quantile(r, 1.0), zmin);
    fflush(fp);
    if (isnap < snaps.size() && S.t / tau >= snaps[isnap]) {
      char fn[32];
      snprintf(fn, sizeof fn, "_T%.2f.csv", snaps[isnap++]);
      dump_xyz(S, base.substr(0, base.size() - 4) + fn);
    }
  };
  sph_advance(S, num("Tend", 0.8) * tau, num("dTout", 0.005) * tau, out);
  fclose(fp);
  printf("sph_impact: n %d  d0/dx %.1f  We %.0f  tau %.3e s  done\n", S.n, dv / S.dx, We, tau);
}

// largest connected fraction (links shorter than 1.5 dx)
static double largest_cluster(SPH &S)
{
  std::vector<int> par(S.n);
  std::iota(par.begin(), par.end(), 0);
  std::function<int(int)> find = [&](int i) { while (par[i] != i) i = par[i] = par[par[i]]; return i; };
  std::vector<std::vector<std::pair<int, int>>> links(omp_get_max_threads());
  const double lmax = 1.5 * S.dx;
  S.pairs([&](int i, int j, const double *, double r) {
    if (i < j && r < lmax) links[omp_get_thread_num()].emplace_back(i, j);
  });
  for (auto &lt : links)
    for (auto &l : lt) par[find(l.first)] = find(l.second);
  std::vector<int> cnt(S.n, 0);
  int best = 0;
  for (int i = 0; i < S.n; i++) best = std::max(best, ++cnt[find(i)]);
  return double(best) / S.n;
}
// Pilobolus burst disc + tether, sporangium frame (design 7.17 H): sphere at rest at
// x = rs, the sap disc behind it expands radially; tether pulls toward -x
static void test_sph_disc()
{
  SPH S = sph_setup();
  const double V = num("V", 20) * 1e-12, a0 = num("a0", 0.3e-3), rs = num("rs", 0.3e-3), Ur = num("Ur", 40);
  const double dt_th = num("dt_th", 125e-6), Tth = num("tether", 1) * S.sigma * M_PI * dt_th / 2;
  const double th = V / (M_PI * a0 * a0);
  cubic(S, {-th, -a0 - S.dx, -a0 - S.dx}, {0, a0 + S.dx, a0 + S.dx}, [&](double, double y, double z) { return y * y + z * z <= a0 * a0; });
  for (int i = 0; i < S.n; i++) S.v[3 * i + 1] = Ur * S.x[3 * i + 1] / a0, S.v[3 * i + 2] = Ur * S.x[3 * i + 2] / a0;
  if (num("nosigma", 0) > 0) S.s = 0;
  S.constrain = [&](SPH &P) { // free-slip sphere
    for (int i = 0; i < P.n; i++) {
      double *x = &P.x[3 * i], *v = &P.v[3 * i], d[3] = {x[0] - rs, x[1], x[2]};
      double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
      if (r >= rs || r == 0) continue;
      double vn = 0;
      for (int k = 0; k < 3; k++) d[k] /= r, vn += v[k] * d[k];
      for (int k = 0; k < 3; k++) x[k] = (k == 0 ? rs : 0) + d[k] * rs;
      if (vn < 0) for (int k = 0; k < 3; k++) v[k] -= vn * d[k];
    }
  };
  const double rsel = std::max(0.5 * dt_th, 1.5 * S.dx);
  S.force = [&](SPH &P) { // tether: total Tth toward -x on the near-axis particles
    if (Tth <= 0) return;
    std::vector<int> sel;
    for (int i = 0; i < P.n; i++) if (std::hypot(P.x[3 * i + 1], P.x[3 * i + 2]) < rsel) sel.push_back(i);
    for (int i : sel) P.a[3 * i] -= Tth / (sel.size() * P.m);
  };
  FILE *fp = open_out("sph_disc.csv");
  fprintf(fp, "# n %d V %.3e th %.3e th/dx %.2f a0 %.3e Ur %.1f tether %.3e N c0 %.1f scal %.2f s %.3e\nt,r50,r90,r99,xc,vxc,big\n", S.n, V, th, th / S.dx,
          a0, Ur, Tth, S.c0, S.scal, S.s);
  std::vector<double> snaps = {0, 1e-4, 2e-4, 3e-4, 4.5e-4, 5.5e-4};
  size_t isnap = 0;
  const std::string base = str("out", "sph_disc.csv");
  auto out = [&]() {
    std::vector<double> r(S.n);
    double xc = 0, vc = 0;
    for (int i = 0; i < S.n; i++) r[i] = std::hypot(S.x[3 * i + 1], S.x[3 * i + 2]), xc += S.x[3 * i] / S.n, vc += S.v[3 * i] / S.n;
    fprintf(fp, "%.5e,%.5e,%.5e,%.5e,%.5e,%.4e,%.4f\n", S.t, quantile(r, 0.5), quantile(r, 0.9), quantile(r, 0.99), xc, vc, largest_cluster(S));
    fflush(fp);
    if (isnap < snaps.size() && S.t >= snaps[isnap] - 1e-12) {
      char fn[32];
      snprintf(fn, sizeof fn, "_t%03.0f.csv", snaps[isnap++] * 1e6);
      dump_xyz(S, base.substr(0, base.size() - 4) + fn);
    }
  };
  sph_advance(S, num("tend", 6e-4), num("dtout", 5e-6), out);
  fclose(fp);
  printf("sph_disc: n %d  V %.0f nL  th/dx %.1f  tether %.1f uN  done\n", S.n, V * 1e12, th / S.dx, Tth * 1e6);
}

int main(int argc, char **argv)
{
  if (argc < 2) {
    fprintf(stderr, "usage: pfval <slab|sphere|drop|rp|sheet|collide|cloud> key=value ...\n");
    return 1;
  }
  for (int i = 2; i < argc; i++) {
    std::string a = argv[i];
    auto p = a.find('=');
    if (p != std::string::npos) kv[a.substr(0, p)] = a.substr(p + 1);
  }
  std::string t = argv[1];
  if (t == "slab") test_slab();
  else if (t == "sphere") test_sphere();
  else if (t == "drop") test_drop();
  else if (t == "rp") test_rp();
  else if (t == "sheet") test_sheet();
  else if (t == "collide") test_collide();
  else if (t == "cloud") test_cloud();
  else if (t == "sph_drop") test_sph_drop();
  else if (t == "sph_rp") test_sph_rp();
  else if (t == "sph_tc") test_sph_tc();
  else if (t == "sph_impact") test_sph_impact();
  else if (t == "sph_disc") test_sph_disc();
  else {
    fprintf(stderr, "unknown test %s\n", t.c_str());
    return 1;
  }
  return 0;
}
