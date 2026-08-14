// File: geom.hpp
// License: Apache-2.0
//
// Vectors, 3x2 SVD, closest points, spatial hash.

#ifndef CPU_CONTACT_GEOM_HPP
#define CPU_CONTACT_GEOM_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ccs {

struct Vec3 {
  double x, y, z;
};

inline Vec3 v3(double x, double y, double z) { return {x, y, z}; }

inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(Vec3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline Vec3 operator*(double s, Vec3 a) { return a * s; }
inline Vec3 &operator+=(Vec3 &a, Vec3 b) {
  a.x += b.x;
  a.y += b.y;
  a.z += b.z;
  return a;
}

inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double length2(Vec3 a) { return dot(a, a); }
inline double length(Vec3 a) { return std::sqrt(length2(a)); }

inline Vec3 load(const double *p, int32_t i) {
  return {p[3 * i + 0], p[3 * i + 1], p[3 * i + 2]};
}

inline void store(double *p, int32_t i, Vec3 v) {
  p[3 * i + 0] = v.x;
  p[3 * i + 1] = v.y;
  p[3 * i + 2] = v.z;
}

inline bool finite3(Vec3 a) {
  return std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z);
}

inline Vec3 normalize(Vec3 a) {
  const double n = length(a);
  if (!(n > 1.0e-18)) {
    return {0.0, 0.0, 0.0};
  }
  return a * (1.0 / n);
}

struct Mat32 {
  double m[3][2];
};

struct Svd32 {
  Mat32 u; // 3x2 left
  double s[2];
  double v[2][2];
};

inline bool invert2(double a, double b, double c, double d, double out[2][2]) {
  const double det = a * d - b * c;
  if (!std::isfinite(det) || std::abs(det) < 1.0e-18) {
    return false;
  }
  const double inv = 1.0 / det;
  out[0][0] = d * inv;
  out[0][1] = -b * inv;
  out[1][0] = -c * inv;
  out[1][1] = a * inv;
  return true;
}

// SVD of 3x2 F via 2x2 eigen of F^T F.
inline bool svd32(const Mat32 &f, Svd32 &out) {
  const double a = f.m[0][0] * f.m[0][0] + f.m[1][0] * f.m[1][0] +
                   f.m[2][0] * f.m[2][0];
  const double b = f.m[0][0] * f.m[0][1] + f.m[1][0] * f.m[1][1] +
                   f.m[2][0] * f.m[2][1];
  const double c = f.m[0][1] * f.m[0][1] + f.m[1][1] * f.m[1][1] +
                   f.m[2][1] * f.m[2][1];
  const double tr = a + c;
  const double disc = std::sqrt(std::max(0.0, (a - c) * (a - c) + 4.0 * b * b));
  double l0 = 0.5 * (tr + disc);
  double l1 = 0.5 * (tr - disc);
  if (l0 < l1) {
    std::swap(l0, l1);
  }
  l0 = std::max(0.0, l0);
  l1 = std::max(0.0, l1);

  double v0x = 1.0, v0y = 0.0;
  if (std::abs(b) > 1.0e-18 || std::abs(a - l0) > 1.0e-18) {
    v0x = b;
    v0y = l0 - a;
    if (std::abs(v0x) + std::abs(v0y) < 1.0e-18) {
      v0x = l0 - c;
      v0y = b;
    }
    const double n = std::hypot(v0x, v0y);
    if (n > 1.0e-18) {
      v0x /= n;
      v0y /= n;
    }
  }
  const double v1x = -v0y;
  const double v1y = v0x;
  out.v[0][0] = v0x;
  out.v[1][0] = v0y;
  out.v[0][1] = v1x;
  out.v[1][1] = v1y;
  out.s[0] = std::sqrt(l0);
  out.s[1] = std::sqrt(l1);

  auto fill_u = [&](int col, double vx, double vy, double sigma) {
    Vec3 u = {f.m[0][0] * vx + f.m[0][1] * vy, f.m[1][0] * vx + f.m[1][1] * vy,
              f.m[2][0] * vx + f.m[2][1] * vy};
    if (sigma > 1.0e-12) {
      u = u * (1.0 / sigma);
    } else {
      u = {0.0, 0.0, 0.0};
    }
    out.u.m[0][col] = u.x;
    out.u.m[1][col] = u.y;
    out.u.m[2][col] = u.z;
  };
  fill_u(0, v0x, v0y, out.s[0]);
  fill_u(1, v1x, v1y, out.s[1]);

  Vec3 u0 = {out.u.m[0][0], out.u.m[1][0], out.u.m[2][0]};
  Vec3 u1 = {out.u.m[0][1], out.u.m[1][1], out.u.m[2][1]};
  if (length2(u0) < 1.0e-16) {
    u0 = {1.0, 0.0, 0.0};
  }
  u0 = normalize(u0);
  u1 = u1 - u0 * dot(u1, u0);
  if (length2(u1) < 1.0e-16) {
    Vec3 axis = {1.0, 0.0, 0.0};
    if (std::abs(u0.x) > 0.9) {
      axis = {0.0, 1.0, 0.0};
    }
    u1 = normalize(cross(u0, axis));
  } else {
    u1 = normalize(u1);
  }
  out.u.m[0][0] = u0.x;
  out.u.m[1][0] = u0.y;
  out.u.m[2][0] = u0.z;
  out.u.m[0][1] = u1.x;
  out.u.m[1][1] = u1.y;
  out.u.m[2][1] = u1.z;
  return std::isfinite(out.s[0]) && std::isfinite(out.s[1]);
}

// Closest rotation R mapping rest[4] to curr[4] (both already centred).
// Kabsch: H = sum rest * curr^T, R = V U^T from SVD(H).
inline bool kabsch_rotate(const Vec3 rest[4], const Vec3 curr[4], Vec3 *out_cols) {
  double H[3][3] = {};
  for (int q = 0; q < 4; ++q) {
    const double r[3] = {rest[q].x, rest[q].y, rest[q].z};
    const double c[3] = {curr[q].x, curr[q].y, curr[q].z};
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        H[i][j] += r[i] * c[j];
      }
    }
  }
  double AtA[3][3] = {};
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      for (int k = 0; k < 3; ++k) {
        AtA[i][j] += H[k][i] * H[k][j];
      }
    }
  }
  double V[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  double A[3][3];
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      A[i][j] = AtA[i][j];
    }
  }
  for (int it = 0; it < 24; ++it) {
    int p = 0, q = 1;
    double best = std::abs(A[0][1]);
    if (std::abs(A[0][2]) > best) {
      best = std::abs(A[0][2]);
      p = 0;
      q = 2;
    }
    if (std::abs(A[1][2]) > best) {
      best = std::abs(A[1][2]);
      p = 1;
      q = 2;
    }
    if (best < 1.0e-14) {
      break;
    }
    const double app = A[p][p];
    const double aqq = A[q][q];
    const double apq = A[p][q];
    const double tau = (aqq - app) / (2.0 * apq);
    const double t = (tau >= 0.0 ? 1.0 : -1.0) /
                     (std::abs(tau) + std::sqrt(1.0 + tau * tau));
    const double c = 1.0 / std::sqrt(1.0 + t * t);
    const double s = t * c;
    const double App = c * c * app - 2.0 * s * c * apq + s * s * aqq;
    const double Aqq = s * s * app + 2.0 * s * c * apq + c * c * aqq;
    A[p][p] = App;
    A[q][q] = Aqq;
    A[p][q] = A[q][p] = 0.0;
    for (int r = 0; r < 3; ++r) {
      if (r == p || r == q) {
        continue;
      }
      const double arp = A[r][p];
      const double arq = A[r][q];
      A[r][p] = A[p][r] = c * arp - s * arq;
      A[r][q] = A[q][r] = s * arp + c * arq;
    }
    for (int r = 0; r < 3; ++r) {
      const double vrp = V[r][p];
      const double vrq = V[r][q];
      V[r][p] = c * vrp - s * vrq;
      V[r][q] = s * vrp + c * vrq;
    }
  }
  double U[3][3] = {};
  for (int j = 0; j < 3; ++j) {
    double col[3] = {H[0][0] * V[0][j] + H[0][1] * V[1][j] + H[0][2] * V[2][j],
                     H[1][0] * V[0][j] + H[1][1] * V[1][j] + H[1][2] * V[2][j],
                     H[2][0] * V[0][j] + H[2][1] * V[1][j] + H[2][2] * V[2][j]};
    const double n = std::sqrt(col[0] * col[0] + col[1] * col[1] + col[2] * col[2]);
    if (n > 1.0e-12) {
      col[0] /= n;
      col[1] /= n;
      col[2] /= n;
    }
    U[0][j] = col[0];
    U[1][j] = col[1];
    U[2][j] = col[2];
  }
  double det = U[0][0] * (U[1][1] * U[2][2] - U[1][2] * U[2][1]) -
               U[0][1] * (U[1][0] * U[2][2] - U[1][2] * U[2][0]) +
               U[0][2] * (U[1][0] * U[2][1] - U[1][1] * U[2][0]);
  const double detV = V[0][0] * (V[1][1] * V[2][2] - V[1][2] * V[2][1]) -
                      V[0][1] * (V[1][0] * V[2][2] - V[1][2] * V[2][0]) +
                      V[0][2] * (V[1][0] * V[2][1] - V[1][1] * V[2][0]);
  if (det * detV < 0.0) {
    V[0][2] = -V[0][2];
    V[1][2] = -V[1][2];
    V[2][2] = -V[2][2];
  }
  // R = V U^T
  for (int j = 0; j < 3; ++j) {
    out_cols[j] = {V[0][0] * U[j][0] + V[0][1] * U[j][1] + V[0][2] * U[j][2],
                   V[1][0] * U[j][0] + V[1][1] * U[j][1] + V[1][2] * U[j][2],
                   V[2][0] * U[j][0] + V[2][1] * U[j][1] + V[2][2] * U[j][2]};
  }
  return true;
}

inline Vec3 rotate_by_cols(const Vec3 cols[3], Vec3 v) {
  return cols[0] * v.x + cols[1] * v.y + cols[2] * v.z;
}

// Closest point on triangle abc to p. Returns signed distance along unit n
// if p's projection is inside; otherwise unsigned distance to the feature.
inline Vec3 closest_on_triangle(Vec3 p, Vec3 a, Vec3 b, Vec3 c, Vec3 *normal,
                                double *signed_dist) {
  const Vec3 ab = b - a;
  const Vec3 ac = c - a;
  const Vec3 ap = p - a;
  Vec3 n = cross(ab, ac);
  const double n2 = length2(n);
  if (n2 < 1.0e-24) {
    if (normal) {
      *normal = {0.0, 1.0, 0.0};
    }
    if (signed_dist) {
      *signed_dist = 0.0;
    }
    return a;
  }
  n = n * (1.0 / std::sqrt(n2));
  if (normal) {
    *normal = n;
  }

  const double d1 = dot(ab, ap);
  const double d2 = dot(ac, ap);
  if (d1 <= 0.0 && d2 <= 0.0) {
    if (signed_dist) {
      *signed_dist = dot(p - a, n);
    }
    return a;
  }
  const Vec3 bp = p - b;
  const double d3 = dot(ab, bp);
  const double d4 = dot(ac, bp);
  if (d3 >= 0.0 && d4 <= d3) {
    if (signed_dist) {
      *signed_dist = dot(p - b, n);
    }
    return b;
  }
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
    const double v = d1 / (d1 - d3);
    const Vec3 q = a + ab * v;
    if (signed_dist) {
      *signed_dist = dot(p - q, n);
    }
    return q;
  }
  const Vec3 cp = p - c;
  const double d5 = dot(ab, cp);
  const double d6 = dot(ac, cp);
  if (d6 >= 0.0 && d5 <= d6) {
    if (signed_dist) {
      *signed_dist = dot(p - c, n);
    }
    return c;
  }
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
    const double w = d2 / (d2 - d6);
    const Vec3 q = a + ac * w;
    if (signed_dist) {
      *signed_dist = dot(p - q, n);
    }
    return q;
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
    const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
    const Vec3 q = b + (c - b) * w;
    if (signed_dist) {
      *signed_dist = dot(p - q, n);
    }
    return q;
  }
  const double denom = 1.0 / (va + vb + vc);
  const Vec3 q = a + ab * (vb * denom) + ac * (vc * denom);
  if (signed_dist) {
    *signed_dist = dot(p - q, n);
  }
  return q;
}

inline void closest_on_segments(Vec3 p1, Vec3 q1, Vec3 p2, Vec3 q2, Vec3 *c1,
                                Vec3 *c2) {
  const Vec3 d1 = q1 - p1;
  const Vec3 d2 = q2 - p2;
  const Vec3 r = p1 - p2;
  const double a = length2(d1);
  const double e = length2(d2);
  const double f = dot(d2, r);
  double s = 0.0;
  double t = 0.0;
  if (a <= 1.0e-18 && e <= 1.0e-18) {
    *c1 = p1;
    *c2 = p2;
    return;
  }
  if (a <= 1.0e-18) {
    t = std::clamp(f / e, 0.0, 1.0);
  } else {
    const double c = dot(d1, r);
    if (e <= 1.0e-18) {
      s = std::clamp(-c / a, 0.0, 1.0);
    } else {
      const double b = dot(d1, d2);
      const double denom = a * e - b * b;
      if (denom != 0.0) {
        s = std::clamp((b * f - c * e) / denom, 0.0, 1.0);
      }
      t = (b * s + f) / e;
      if (t < 0.0) {
        t = 0.0;
        s = std::clamp(-c / a, 0.0, 1.0);
      } else if (t > 1.0) {
        t = 1.0;
        s = std::clamp((b - c) / a, 0.0, 1.0);
      }
    }
  }
  *c1 = p1 + d1 * s;
  *c2 = p2 + d2 * t;
}

struct HashGrid {
  double cell = 0.05;
  std::unordered_map<uint64_t, std::vector<int32_t>> bins;

  static uint64_t key(int ix, int iy, int iz) {
    const uint64_t x = static_cast<uint32_t>(ix);
    const uint64_t y = static_cast<uint32_t>(iy);
    const uint64_t z = static_cast<uint32_t>(iz);
    return x * 73856093ull ^ y * 19349663ull ^ z * 83492791ull;
  }

  void clear() { bins.clear(); }

  void insert_aabb(Vec3 mn, Vec3 mx, int32_t id) {
    if (!(cell > 0.0)) {
      cell = 0.05;
    }
    const int x0 = static_cast<int>(std::floor(mn.x / cell));
    const int y0 = static_cast<int>(std::floor(mn.y / cell));
    const int z0 = static_cast<int>(std::floor(mn.z / cell));
    const int x1 = static_cast<int>(std::floor(mx.x / cell));
    const int y1 = static_cast<int>(std::floor(mx.y / cell));
    const int z1 = static_cast<int>(std::floor(mx.z / cell));
    for (int ix = x0; ix <= x1; ++ix) {
      for (int iy = y0; iy <= y1; ++iy) {
        for (int iz = z0; iz <= z1; ++iz) {
          bins[key(ix, iy, iz)].push_back(id);
        }
      }
    }
  }

  void query_aabb(Vec3 mn, Vec3 mx, std::vector<int32_t> &out) const {
    out.clear();
    if (bins.empty() || !(cell > 0.0)) {
      return;
    }
    const int x0 = static_cast<int>(std::floor(mn.x / cell));
    const int y0 = static_cast<int>(std::floor(mn.y / cell));
    const int z0 = static_cast<int>(std::floor(mn.z / cell));
    const int x1 = static_cast<int>(std::floor(mx.x / cell));
    const int y1 = static_cast<int>(std::floor(mx.y / cell));
    const int z1 = static_cast<int>(std::floor(mx.z / cell));
    for (int ix = x0; ix <= x1; ++ix) {
      for (int iy = y0; iy <= y1; ++iy) {
        for (int iz = z0; iz <= z1; ++iz) {
          const auto it = bins.find(key(ix, iy, iz));
          if (it == bins.end()) {
            continue;
          }
          out.insert(out.end(), it->second.begin(), it->second.end());
        }
      }
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
  }
};

struct Triplet {
  int r, c;
  double v;
};

struct SpMat {
  int n = 0;
  std::vector<int> row_ptr;
  std::vector<int> col;
  std::vector<double> val;
  std::vector<double> diag;

  void build(int dim, std::vector<Triplet> trips) {
    n = dim;
    std::sort(trips.begin(), trips.end(), [](const Triplet &a, const Triplet &b) {
      if (a.r != b.r) {
        return a.r < b.r;
      }
      return a.c < b.c;
    });
    std::vector<Triplet> merged;
    merged.reserve(trips.size());
    for (const Triplet &t : trips) {
      if (t.r < 0 || t.c < 0 || t.r >= n || t.c >= n) {
        continue;
      }
      if (!merged.empty() && merged.back().r == t.r && merged.back().c == t.c) {
        merged.back().v += t.v;
      } else {
        merged.push_back(t);
      }
    }
    row_ptr.assign(static_cast<size_t>(n + 1), 0);
    for (const Triplet &t : merged) {
      row_ptr[static_cast<size_t>(t.r + 1)] += 1;
    }
    for (int i = 0; i < n; ++i) {
      row_ptr[static_cast<size_t>(i + 1)] += row_ptr[static_cast<size_t>(i)];
    }
    const int nnz = row_ptr[static_cast<size_t>(n)];
    col.assign(static_cast<size_t>(nnz), 0);
    val.assign(static_cast<size_t>(nnz), 0.0);
    diag.assign(static_cast<size_t>(n), 0.0);
    std::vector<int> cursor = row_ptr;
    for (const Triplet &t : merged) {
      const int k = cursor[static_cast<size_t>(t.r)]++;
      col[static_cast<size_t>(k)] = t.c;
      val[static_cast<size_t>(k)] = t.v;
      if (t.r == t.c) {
        diag[static_cast<size_t>(t.r)] = t.v;
      }
    }
  }

  void mul(const double *x, double *y) const {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      double sum = 0.0;
      const int a = row_ptr[static_cast<size_t>(i)];
      const int b = row_ptr[static_cast<size_t>(i + 1)];
      for (int k = a; k < b; ++k) {
        sum += val[static_cast<size_t>(k)] * x[col[static_cast<size_t>(k)]];
      }
      y[i] = sum;
    }
  }
};

inline int pcg_solve(const SpMat &a, const double *b, double *x, int max_iter,
                     double tol) {
  const int n = a.n;
  std::vector<double> r(static_cast<size_t>(n));
  std::vector<double> z(static_cast<size_t>(n));
  std::vector<double> p(static_cast<size_t>(n));
  std::vector<double> ap(static_cast<size_t>(n));
  a.mul(x, r.data());
  double b2 = 0.0;
  double rz = 0.0;
  for (int i = 0; i < n; ++i) {
    r[static_cast<size_t>(i)] = b[i] - r[static_cast<size_t>(i)];
    const double d = std::abs(a.diag[static_cast<size_t>(i)]) > 1.0e-18
                         ? a.diag[static_cast<size_t>(i)]
                         : 1.0;
    z[static_cast<size_t>(i)] = r[static_cast<size_t>(i)] / d;
    p[static_cast<size_t>(i)] = z[static_cast<size_t>(i)];
    b2 += b[i] * b[i];
    rz += r[static_cast<size_t>(i)] * z[static_cast<size_t>(i)];
  }
  if (b2 < 1.0e-30) {
    for (int i = 0; i < n; ++i) {
      x[i] = 0.0;
    }
    return 0;
  }
  const double thresh = tol * tol * b2;
  if (max_iter < 1) {
    max_iter = 1;
  }
  for (int it = 0; it < max_iter; ++it) {
    a.mul(p.data(), ap.data());
    double pap = 0.0;
    for (int i = 0; i < n; ++i) {
      pap += p[static_cast<size_t>(i)] * ap[static_cast<size_t>(i)];
    }
    if (!(std::abs(pap) > 1.0e-30)) {
      return it;
    }
    const double alpha = rz / pap;
    double r2 = 0.0;
    for (int i = 0; i < n; ++i) {
      x[i] += alpha * p[static_cast<size_t>(i)];
      r[static_cast<size_t>(i)] -= alpha * ap[static_cast<size_t>(i)];
      r2 += r[static_cast<size_t>(i)] * r[static_cast<size_t>(i)];
    }
    if (r2 < thresh) {
      return it + 1;
    }
    double rz_new = 0.0;
    for (int i = 0; i < n; ++i) {
      const double d = std::abs(a.diag[static_cast<size_t>(i)]) > 1.0e-18
                           ? a.diag[static_cast<size_t>(i)]
                           : 1.0;
      z[static_cast<size_t>(i)] = r[static_cast<size_t>(i)] / d;
      rz_new += r[static_cast<size_t>(i)] * z[static_cast<size_t>(i)];
    }
    const double beta = rz_new / rz;
    rz = rz_new;
    for (int i = 0; i < n; ++i) {
      p[static_cast<size_t>(i)] =
          z[static_cast<size_t>(i)] + beta * p[static_cast<size_t>(i)];
    }
  }
  return max_iter;
}

} // namespace ccs

#endif
