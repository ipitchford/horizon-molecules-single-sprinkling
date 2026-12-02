// Direct Poisson check of the first-order spherical horizon-molecule coefficient (d = 4).
// Geometry: Minkowski space, slice t = 0, expanding null sphere |x| = R + t, far side = interior.
// Unit sprinkling density. Points are sampled in a layer of depth T below the slice and a radial shell about r = R
// (width 2T on both sides for the flat slice, wider for the hyperboloid) that contains the complete capped cone of
// every eligible anchor; the program checks this for every scored anchor and exits with status 3 otherwise.
// For every near-side anchor a (|x_a| > R + t_a) we count N = points in its capped future cone and
// Np = those on the far side. H_n += [N == Np == n]. The thinned conditional mean
// U_n(p) += p^(n+1) C(Np, n) (1-p)^(N-n) is accumulated for p = 1/2 and p = 1/4.
// Optional fifth argument a > 0 replaces the flat slice by the hyperboloid t = sqrt(a^2+r^2) - sqrt(a^2+R^2)
// (extrinsic curvature K_ij = h_ij / a), which still meets the null sphere at r = R, t = 0.
// Usage: sphere4 R reps T seed [a]  -> CSV rows: R,rep,npoints,H1,H2,H3,U1_p2,U2_p2,U3_p2,U1_p4,U2_p4,U3_p4
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <unordered_map>
#include <vector>
#include <array>
#include <cstdint>
struct P { double t, x, y, z, r; bool far; };
static double binom(int n, int k) { if (k < 0 || k > n) return 0; double b = 1; for (int i = 1; i <= k; ++i) b = b * (n - k + i) / i; return b; }
int main(int argc, char** argv) {
  if (argc != 5 && argc != 6) { std::fprintf(stderr, "usage: sphere4 R reps T seed [a]\n"); return 2; }
  const double R = std::atof(argv[1]); const int reps = std::atoi(argv[2]);
  const double T = std::atof(argv[3]); const unsigned long long seed = std::strtoull(argv[4], nullptr, 10);
  const double A = (argc == 6) ? std::atof(argv[5]) : 0.0;
  if (A < 0) { std::fprintf(stderr, "need a >= 0\n"); return 2; }
  const double c0 = (A > 0) ? std::sqrt(A * A + R * R) : 0.0;
  auto slice = [&](double r) { return (A > 0) ? std::sqrt(A * A + r * r) - c0 : 0.0; };
  if (!(R > 3 * T) || reps < 1 || !(T > 0)) { std::fprintf(stderr, "need R > 3T, reps >= 1, T > 0\n"); return 2; }
  // Radial extent of the sampled shell. An eligible anchor of depth s <= T has |r_a - R| <= s / (1 - g), with g the
  // slice slope on its side of the cut; its capped cone reaches at most s inwards and s / (1 - G) outwards, G the
  // largest slope in the shell. Hence inner width T + T/(1 - g(R)) and outer width W = 2T/(1 - g(R + W)) suffice.
  // For the flat slice both widths are 2T. Every scored anchor is re-checked below.
  auto slope = [&](double r) { return (A > 0) ? r / std::sqrt(A * A + r * r) : 0.0; };
  if (!std::isfinite(R) || !std::isfinite(T) || !std::isfinite(A)) { std::fprintf(stderr, "non-finite input\n"); return 2; }
  double wout = 2 * T;
  bool converged = false;
  for (int it = 0; it < 1000; ++it) {
    const double gs = slope(R + wout);
    if (!(gs < 1.0) || !std::isfinite(gs)) break;
    const double next = 2 * T / (1.0 - gs);
    if (!std::isfinite(next) || next > 1e6 * (R + T)) break;
    if (std::fabs(next - wout) <= 1e-12 * next) { wout = next; converged = true; break; }
    wout = next;
  }
  // the shell must satisfy the width inequality wout >= 2T / (1 - g(R + wout)) with g < 1
  if (!converged || !(slope(R + wout) < 1.0) || !(wout * (1.0 - slope(R + wout)) >= 2 * T * (1 - 1e-9))) {
    std::fprintf(stderr, "no admissible outer shell width for these parameters\n"); return 2;
  }
  const double win = T + T / (1.0 - slope(R));
  if (!(R - win > 0)) { std::fprintf(stderr, "shell does not fit: R - inner width <= 0\n"); return 2; }
  const double rmin = R - win, rmax = R + wout;
  const double vol = (4.0 * M_PI / 3.0) * (rmax * rmax * rmax - rmin * rmin * rmin) * T;
  std::mt19937_64 gen(seed);
  std::uniform_real_distribution<double> U01(0.0, 1.0);
  std::normal_distribution<double> N01(0.0, 1.0);
  std::poisson_distribution<long long> pois(vol);
  // Every sampled point lies within depth T below the slice. With slice slope at most g < 1 a capped cone
  // from depth s <= T has spatial radius at most T / (1 - g); for the flat slice g = 0.
  const double g = (A > 0) ? rmax / std::sqrt(A * A + rmax * rmax) : 0.0;
  const double cell = T / (1.0 - g);
  std::printf("R,rep,npoints,H1,H2,H3,U1_p2,U2_p2,U3_p2,U1_p4,U2_p4,U3_p4\n");
  for (int rep = 0; rep < reps; ++rep) {
    long long n = pois(gen);
    std::vector<P> pts; pts.reserve(n);
    for (long long i = 0; i < n; ++i) {
      double u = U01(gen);
      double r = std::cbrt(rmin * rmin * rmin + (rmax * rmax * rmax - rmin * rmin * rmin) * u);
      double a = N01(gen), b = N01(gen), c = N01(gen); double nn = std::sqrt(a * a + b * b + c * c);
      double t = slice(r) - T * U01(gen);
      pts.push_back({t, r * a / nn, r * b / nn, r * c / nn, r, r < R + t});
    }
    auto key = [&](const P& p) {
      int64_t i = (int64_t)std::floor(p.x / cell), j = (int64_t)std::floor(p.y / cell), k = (int64_t)std::floor(p.z / cell);
      return ((i + 100000) * 200003 + (j + 100000)) * 200003 + (k + 100000);
    };
    std::unordered_map<int64_t, std::vector<int>> grid; grid.reserve(n / 8 + 16);
    for (int i = 0; i < (int)pts.size(); ++i) grid[key(pts[i])].push_back(i);
    long long H[4] = {0, 0, 0, 0}; double U2[4] = {0, 0, 0, 0}, U4[4] = {0, 0, 0, 0};
    for (int ia = 0; ia < (int)pts.size(); ++ia) {
      const P& a = pts[ia];
      if (a.far) continue;                       // anchors lie on the near side
      double s = -a.t;
      // Ineligible anchors are skipped. A far-side point b below the slice has r_b < R and slice(r_b) < 0 (the slice
      // slope is below one), so reaching it needs r_a < R + 2 t_b - t_a < R - t_a = R + s. The test below skips only
      // anchors with r_a >= R + slice(r_a) + s, which for slice(r_a) >= 0 implies r_a >= R + s; for r_a < R it skips nothing.
      if (a.r >= R + slice(a.r) + s) continue;
      // Containment check: the complete capped cone of this anchor must lie inside the sampled shell.
      const double depth = slice(a.r) - a.t;     // depth below the slice (equals s for the flat slice)
      if (a.r - depth < rmin || a.r + depth / (1.0 - g) > rmax) {
        std::fprintf(stderr, "containment check failed: anchor r=%.6f depth=%.6f\n", a.r, depth); return 3;
      }
      int64_t i0 = (int64_t)std::floor(a.x / cell), j0 = (int64_t)std::floor(a.y / cell), k0 = (int64_t)std::floor(a.z / cell);
      int N = 0, Np = 0;
      for (int di = -1; di <= 1; ++di) for (int dj = -1; dj <= 1; ++dj) for (int dk = -1; dk <= 1; ++dk) {
        int64_t kk = ((i0 + di + 100000) * 200003 + (j0 + dj + 100000)) * 200003 + (k0 + dk + 100000);
        auto it = grid.find(kk); if (it == grid.end()) continue;
        for (int ib : it->second) {
          const P& b = pts[ib]; double dt = b.t - a.t; if (dt <= 0) continue;
          double dx = b.x - a.x, dy = b.y - a.y, dz = b.z - a.z;
          if (dx * dx + dy * dy + dz * dz < dt * dt) { ++N; if (b.far) ++Np; }
        }
      }
      if (N >= 1 && N <= 3 && Np == N) H[N] += 1;
      for (int m = 1; m <= 3; ++m) {
        if (Np < m) continue;
        U2[m] += std::pow(0.5, m + 1) * binom(Np, m) * std::pow(0.5, N - m);
        U4[m] += std::pow(0.25, m + 1) * binom(Np, m) * std::pow(0.75, N - m);
      }
    }
    std::printf("%.6g,%d,%zu,%lld,%lld,%lld,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n", R, rep, pts.size(), H[1], H[2], H[3],
                U2[1], U2[2], U2[3], U4[1], U4[2], U4[3]);
    std::fflush(stdout);
  }
  return 0;
}
