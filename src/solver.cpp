// File: solver.cpp
// License: Apache-2.0
//
// Projective Dynamics (ARAP + flat-rest bend + stitch) + strain-limit
// + gap contact with CCD and intersection reject. No pins.

#include "solver.hpp"

#include "intersect_core.hpp"

#include <map>
#include <utility>

namespace ccs {
namespace {

constexpr double kEps = 1.0e-18;

bool finite_triples(const double *xyz, int32_t n) {
  if (n == 0) {
    return true;
  }
  if (xyz == nullptr) {
    return false;
  }
  for (int32_t i = 0; i < n * 3; ++i) {
    if (!std::isfinite(xyz[i])) {
      return false;
    }
  }
  return true;
}

bool faces_ok(const int32_t *faces, int32_t n_faces, int32_t n_verts) {
  if (n_faces == 0) {
    return true;
  }
  if (faces == nullptr) {
    return false;
  }
  for (int32_t i = 0; i < n_faces * 3; ++i) {
    if (faces[i] < 0 || faces[i] >= n_verts) {
      return false;
    }
  }
  return true;
}

struct Aabb {
  Vec3 mn, mx;
};

Aabb tri_aabb(Vec3 a, Vec3 b, Vec3 c, double pad) {
  Aabb box;
  box.mn = {std::min(a.x, std::min(b.x, c.x)) - pad,
            std::min(a.y, std::min(b.y, c.y)) - pad,
            std::min(a.z, std::min(b.z, c.z)) - pad};
  box.mx = {std::max(a.x, std::max(b.x, c.x)) + pad,
            std::max(a.y, std::max(b.y, c.y)) + pad,
            std::max(a.z, std::max(b.z, c.z)) + pad};
  return box;
}

bool share_vertex(int32_t a0, int32_t a1, int32_t a2, int32_t b0, int32_t b1,
                  int32_t b2) {
  return a0 == b0 || a0 == b1 || a0 == b2 || a1 == b0 || a1 == b1 || a1 == b2 ||
         a2 == b0 || a2 == b1 || a2 == b2;
}

Vec3 tri_barycentric(Vec3 p, Vec3 a, Vec3 b, Vec3 c) {
  const Vec3 v0 = b - a;
  const Vec3 v1 = c - a;
  const Vec3 v2 = p - a;
  const double d00 = dot(v0, v0);
  const double d01 = dot(v0, v1);
  const double d11 = dot(v1, v1);
  const double d20 = dot(v2, v0);
  const double d21 = dot(v2, v1);
  const double denom = d00 * d11 - d01 * d01;
  if (!(std::fabs(denom) > 1.0e-18)) {
    return {1.0, 0.0, 0.0};
  }
  const double v = (d11 * d20 - d01 * d21) / denom;
  const double w = (d00 * d21 - d01 * d20) / denom;
  return {1.0 - v - w, v, w};
}

bool edge_in_tri(int32_t e0, int32_t e1, int32_t t0, int32_t t1, int32_t t2) {
  return e0 == t0 || e0 == t1 || e0 == t2 || e1 == t0 || e1 == t1 || e1 == t2;
}

bool edge_tri_hit(Vec3 e0, Vec3 e1, Vec3 v0, Vec3 v1, Vec3 v2) {
  const double a[3] = {e0.x, e0.y, e0.z};
  const double b[3] = {e1.x, e1.y, e1.z};
  const double p0[3] = {v0.x, v0.y, v0.z};
  const double p1[3] = {v1.x, v1.y, v1.z};
  const double p2[3] = {v2.x, v2.y, v2.z};
  return ppf_isect::edge_triangle_intersect<double>(a, b, p0, p1, p2);
}

void face_deformation(const double *xyz, const FacePre &fp, Mat32 *f,
                      double *smax) {
  const Vec3 x0 = load(xyz, fp.v[0]);
  const Vec3 x1 = load(xyz, fp.v[1]);
  const Vec3 x2 = load(xyz, fp.v[2]);
  // F = X * B, X columns are vertices.
  for (int j = 0; j < 2; ++j) {
    f->m[0][j] = x0.x * fp.b[0][j] + x1.x * fp.b[1][j] + x2.x * fp.b[2][j];
    f->m[1][j] = x0.y * fp.b[0][j] + x1.y * fp.b[1][j] + x2.y * fp.b[2][j];
    f->m[2][j] = x0.z * fp.b[0][j] + x1.z * fp.b[1][j] + x2.z * fp.b[2][j];
  }
  Svd32 svd{};
  if (!svd32(*f, svd)) {
    *smax = 1.0;
    return;
  }
  *smax = std::max(svd.s[0], svd.s[1]);
}

void arap_target(const Mat32 &f, Mat32 *r) {
  Svd32 svd{};
  if (!svd32(f, svd)) {
    *r = f;
    return;
  }
  // Polar: R = U V^T, orthonormal columns.
  for (int i = 0; i < 3; ++i) {
    const double u0 = svd.u.m[i][0];
    const double u1 = svd.u.m[i][1];
    r->m[i][0] = u0 * svd.v[0][0] + u1 * svd.v[0][1];
    r->m[i][1] = u0 * svd.v[1][0] + u1 * svd.v[1][1];
  }
}

void contact_project(Session *s, std::vector<double> &xyz);

void project_strain(Session *s, std::vector<double> &xyz) {
  if (!(s->param.strain_limit > 0.0) || s->face_pre.empty()) {
    return;
  }
  const int32_t n = static_cast<int32_t>(xyz.size() / 3);
  std::vector<Vec3> acc(static_cast<size_t>(n), {0.0, 0.0, 0.0});
  std::vector<int> cnt(static_cast<size_t>(n), 0);
  const double cap = 1.0 + s->param.strain_limit;
  for (const FacePre &fp : s->face_pre) {
    Mat32 f{};
    double smax = 1.0;
    face_deformation(xyz.data(), fp, &f, &smax);
    if (!(smax > cap)) {
      continue;
    }
    const double scale = cap / smax;
    const Vec3 x0 = load(xyz.data(), fp.v[0]);
    const Vec3 x1 = load(xyz.data(), fp.v[1]);
    const Vec3 x2 = load(xyz.data(), fp.v[2]);
    const Vec3 c = (x0 + x1 + x2) * (1.0 / 3.0);
    const Vec3 y0 = c + (x0 - c) * scale;
    const Vec3 y1 = c + (x1 - c) * scale;
    const Vec3 y2 = c + (x2 - c) * scale;
    acc[static_cast<size_t>(fp.v[0])] += y0;
    acc[static_cast<size_t>(fp.v[1])] += y1;
    acc[static_cast<size_t>(fp.v[2])] += y2;
    cnt[static_cast<size_t>(fp.v[0])] += 1;
    cnt[static_cast<size_t>(fp.v[1])] += 1;
    cnt[static_cast<size_t>(fp.v[2])] += 1;
  }
  for (int32_t i = 0; i < n; ++i) {
    if (cnt[static_cast<size_t>(i)] == 0) {
      continue;
    }
    store(xyz.data(), i,
          acc[static_cast<size_t>(i)] *
              (1.0 / static_cast<double>(cnt[static_cast<size_t>(i)])));
  }
}

void pd_step(Session *s, const std::vector<double> &y, std::vector<double> &x) {
  const int n = static_cast<int>(x.size() / 3);
  if (n == 0 || !s->lhs_valid) {
    return;
  }
  const double inv_dt2 = 1.0 / (s->param.dt * s->param.dt);
  std::vector<double> bx(static_cast<size_t>(n));
  std::vector<double> by(static_cast<size_t>(n));
  std::vector<double> bz(static_cast<size_t>(n));
  const int iters = s->param.max_iters;
  for (int it = 0; it < iters; ++it) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      const double m = s->mass[static_cast<size_t>(i)] * inv_dt2;
      bx[static_cast<size_t>(i)] = m * y[static_cast<size_t>(3 * i + 0)];
      by[static_cast<size_t>(i)] = m * y[static_cast<size_t>(3 * i + 1)];
      bz[static_cast<size_t>(i)] = m * y[static_cast<size_t>(3 * i + 2)];
    }
    const double k_spring = std::max(s->param.stitch_stiffness, 0.0);
    for (const EdgeSpring &es : s->edge_springs) {
      const Vec3 xi = load(x.data(), es.i);
      const Vec3 xj = load(x.data(), es.j);
      const Vec3 dlt = xj - xi;
      const double len = length(dlt);
      if (len < 1.0e-12 || !(es.l0 > 0.0)) {
        continue;
      }
      const Vec3 d = dlt * (es.l0 / len);
      bx[static_cast<size_t>(es.i)] -= k_spring * d.x;
      by[static_cast<size_t>(es.i)] -= k_spring * d.y;
      bz[static_cast<size_t>(es.i)] -= k_spring * d.z;
      bx[static_cast<size_t>(es.j)] += k_spring * d.x;
      by[static_cast<size_t>(es.j)] += k_spring * d.y;
      bz[static_cast<size_t>(es.j)] += k_spring * d.z;
    }
    for (const FacePre &fp : s->face_pre) {
      Mat32 f{};
      double smax = 1.0;
      face_deformation(x.data(), fp, &f, &smax);
      Mat32 r{};
      arap_target(f, &r);
      for (int a = 0; a < 3; ++a) {
        const int va = fp.v[a];
        // w * R * B.row(a)^T
        const double b0 = fp.b[a][0];
        const double b1 = fp.b[a][1];
        bx[static_cast<size_t>(va)] +=
            fp.w * (r.m[0][0] * b0 + r.m[0][1] * b1);
        by[static_cast<size_t>(va)] +=
            fp.w * (r.m[1][0] * b0 + r.m[1][1] * b1);
        bz[static_cast<size_t>(va)] +=
            fp.w * (r.m[2][0] * b0 + r.m[2][1] * b1);
      }
    }
    // PPF-style bend: target is rest_vec rotated into the current hinge
    // frame. A flat rest (rest_vec ≈ 0) keeps the old planar target.
    for (const HingePre &hp : s->hinge_pre) {
      Vec3 target = {0.0, 0.0, 0.0};
      if (length2(hp.rest_vec) > 1.0e-16) {
        Vec3 cur[4];
        Vec3 cen = {0.0, 0.0, 0.0};
        for (int a = 0; a < 4; ++a) {
          cur[a] = load(x.data(), hp.v[a]);
          cen += cur[a];
        }
        cen = cen * 0.25;
        for (int a = 0; a < 4; ++a) {
          cur[a] = cur[a] - cen;
        }
        Vec3 R[3];
        if (kabsch_rotate(hp.rest_p, cur, R)) {
          target = rotate_by_cols(R, hp.rest_vec);
        }
      }
      for (int a = 0; a < 4; ++a) {
        const int va = hp.v[a];
        const double w = hp.w * hp.c[a];
        bx[static_cast<size_t>(va)] += w * target.x;
        by[static_cast<size_t>(va)] += w * target.y;
        bz[static_cast<size_t>(va)] += w * target.z;
      }
    }
    std::vector<double> xx(static_cast<size_t>(n));
    std::vector<double> xy(static_cast<size_t>(n));
    std::vector<double> xz(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      xx[static_cast<size_t>(i)] = x[static_cast<size_t>(3 * i + 0)];
      xy[static_cast<size_t>(i)] = x[static_cast<size_t>(3 * i + 1)];
      xz[static_cast<size_t>(i)] = x[static_cast<size_t>(3 * i + 2)];
    }
    pcg_solve(s->lhs, bx.data(), xx.data(), std::max(80, n), 1.0e-8);
    pcg_solve(s->lhs, by.data(), xy.data(), std::max(80, n), 1.0e-8);
    pcg_solve(s->lhs, bz.data(), xz.data(), std::max(80, n), 1.0e-8);
    for (int i = 0; i < n; ++i) {
      x[static_cast<size_t>(3 * i + 0)] = xx[static_cast<size_t>(i)];
      x[static_cast<size_t>(3 * i + 1)] = xy[static_cast<size_t>(i)];
      x[static_cast<size_t>(3 * i + 2)] = xz[static_cast<size_t>(i)];
    }
    if ((it + 1) % 4 == 0) {
      contact_project(s, x);
    }
  }
  for (int pass = 0; pass < 3; ++pass) {
    project_strain(s, x);
  }
  contact_project(s, x);
}

void build_tri_grid(const double *verts, const int32_t *faces, int32_t n_faces,
                    double pad, HashGrid *grid) {
  grid->clear();
  double mean = 0.0;
  int counted = 0;
  for (int32_t t = 0; t < n_faces; ++t) {
    const Vec3 a = load(verts, faces[3 * t + 0]);
    const Vec3 b = load(verts, faces[3 * t + 1]);
    const Vec3 c = load(verts, faces[3 * t + 2]);
    mean += length(b - a) + length(c - b) + length(a - c);
    counted += 3;
  }
  grid->cell = std::max(pad * 2.0, counted > 0 ? mean / counted : 0.05);
  for (int32_t t = 0; t < n_faces; ++t) {
    const Vec3 a = load(verts, faces[3 * t + 0]);
    const Vec3 b = load(verts, faces[3 * t + 1]);
    const Vec3 c = load(verts, faces[3 * t + 2]);
    const Aabb box = tri_aabb(a, b, c, pad);
    grid->insert_aabb(box.mn, box.mx, t);
  }
}

void orient_static(Session *s, bool force = false) {
  const int32_t nsf = static_cast<int32_t>(s->static_faces.size() / 3);
  if (!force && static_cast<int32_t>(s->static_n.size()) == nsf && nsf > 0) {
    return;
  }
  s->static_n.clear();
  if (nsf == 0) {
    return;
  }
  const int32_t nsv = static_cast<int32_t>(s->static_verts.size() / 3);
  const int32_t nv = static_cast<int32_t>(s->rest.size() / 3);
  if (nv == 0 || nsv == 0) {
    s->static_n.assign(static_cast<size_t>(nsf), {0.0, 1.0, 0.0});
    return;
  }
  Vec3 cloth_com = {0.0, 0.0, 0.0};
  const double *cloth_xyz =
      s->curr.empty() ? s->rest.data() : s->curr.data();
  for (int32_t i = 0; i < nv; ++i) {
    cloth_com += load(cloth_xyz, i);
  }
  cloth_com = cloth_com * (1.0 / static_cast<double>(nv));
  Vec3 body_com = {0.0, 0.0, 0.0};
  Vec3 bmin = load(s->static_verts.data(), 0);
  Vec3 bmax = bmin;
  for (int32_t i = 0; i < nsv; ++i) {
    const Vec3 p = load(s->static_verts.data(), i);
    body_com += p;
    bmin.x = std::min(bmin.x, p.x);
    bmin.y = std::min(bmin.y, p.y);
    bmin.z = std::min(bmin.z, p.z);
    bmax.x = std::max(bmax.x, p.x);
    bmax.y = std::max(bmax.y, p.y);
    bmax.z = std::max(bmax.z, p.z);
  }
  body_com = body_com * (1.0 / static_cast<double>(nsv));
  // Worn garment: cloth COM sits inside the body AABB, so "toward cloth"
  // would flip STATIC normals inward and suck the cloth through the skin.
  // Drape-on-floor / sheet-on-sphere: cloth COM is outside, keep the old
  // "face the cloth" rule so a one-sided floor still points up.
  const bool worn =
      cloth_com.x >= bmin.x && cloth_com.x <= bmax.x &&
      cloth_com.y >= bmin.y && cloth_com.y <= bmax.y &&
      cloth_com.z >= bmin.z && cloth_com.z <= bmax.z;
  s->static_n.resize(static_cast<size_t>(nsf));
  for (int32_t t = 0; t < nsf; ++t) {
    const int32_t *f = s->static_faces.data() + 3 * t;
    const Vec3 a = load(s->static_verts.data(), f[0]);
    const Vec3 b = load(s->static_verts.data(), f[1]);
    const Vec3 c = load(s->static_verts.data(), f[2]);
    Vec3 n = cross(b - a, c - a);
    const double ln = length(n);
    if (ln < 1.0e-16) {
      s->static_n[static_cast<size_t>(t)] = {0.0, 1.0, 0.0};
      continue;
    }
    n = n * (1.0 / ln);
    const Vec3 fc = (a + b + c) * (1.0 / 3.0);
    const Vec3 aim = worn ? (fc - body_com) : (cloth_com - fc);
    if (dot(n, aim) < 0.0) {
      n = n * -1.0;
    }
    s->static_n[static_cast<size_t>(t)] = n;
  }
}

void combined_mesh(const Session *s, const double *shell_xyz,
                   std::vector<double> *all_v, std::vector<int32_t> *all_f,
                   int32_t *n_shell_faces) {
  all_v->assign(shell_xyz, shell_xyz + s->curr.size());
  all_v->insert(all_v->end(), s->static_verts.begin(), s->static_verts.end());
  all_f->assign(s->faces.begin(), s->faces.end());
  const int32_t off = static_cast<int32_t>(s->curr.size() / 3);
  for (size_t i = 0; i < s->static_faces.size(); ++i) {
    all_f->push_back(s->static_faces[i] + off);
  }
  *n_shell_faces = static_cast<int32_t>(s->faces.size() / 3);
}

void apply_static_carry(Session *s, std::vector<double> &xyz) {
  if (!s->carry_pending) {
    return;
  }
  s->carry_pending = false;
  if (s->static_prev.size() != s->static_verts.size() ||
      s->static_faces.empty()) {
    return;
  }
  const int32_t n_shell = static_cast<int32_t>(xyz.size() / 3);
  const int32_t nsf = static_cast<int32_t>(s->static_faces.size() / 3);
  const double gap = std::max(s->param.contact_gap, 1.0e-6);
  const double band = std::max(0.02, 20.0 * gap);
  HashGrid grid;
  build_tri_grid(s->static_verts.data(), s->static_faces.data(), nsf, band,
                 &grid);
  std::vector<int32_t> near;
  for (int32_t i = 0; i < n_shell; ++i) {
    const Vec3 p = load(xyz.data(), i);
    const Vec3 mn = {p.x - band, p.y - band, p.z - band};
    const Vec3 mx = {p.x + band, p.y + band, p.z + band};
    grid.query_aabb(mn, mx, near);
    double best = band;
    Vec3 du = {0.0, 0.0, 0.0};
    bool hit = false;
    for (int32_t t : near) {
      if (t < 0 || t >= nsf) {
        continue;
      }
      const int32_t *f = s->static_faces.data() + 3 * t;
      const Vec3 a = load(s->static_verts.data(), f[0]);
      const Vec3 b = load(s->static_verts.data(), f[1]);
      const Vec3 c = load(s->static_verts.data(), f[2]);
      Vec3 n{};
      double sd = 0.0;
      const Vec3 q = closest_on_triangle(p, a, b, c, &n, &sd);
      const double dist = length(p - q);
      if (dist > best) {
        continue;
      }
      best = dist;
      const Vec3 bw = tri_barycentric(q, a, b, c);
      const Vec3 a0 = load(s->static_prev.data(), f[0]);
      const Vec3 b0 = load(s->static_prev.data(), f[1]);
      const Vec3 c0 = load(s->static_prev.data(), f[2]);
      du = (a - a0) * bw.x + (b - b0) * bw.y + (c - c0) * bw.z;
      hit = true;
    }
    if (hit) {
      store(xyz.data(), i, p + du);
    }
  }
}

void contact_project(Session *s, std::vector<double> &xyz) {
  const int32_t n_shell = static_cast<int32_t>(xyz.size() / 3);
  const int32_t n_sf = static_cast<int32_t>(s->faces.size() / 3);
  if (n_shell == 0) {
    return;
  }
  const double gap = std::max(s->param.contact_gap, 1.0e-6);
  const double band = std::max(0.02, 20.0 * gap);
  const double max_push = std::max(5.0 * gap, 0.005);
  const bool self_on = s->param.contact_self != 0;
  std::vector<double> all_v;
  std::vector<int32_t> all_f;
  int32_t n_shell_faces = 0;
  combined_mesh(s, xyz.data(), &all_v, &all_f, &n_shell_faces);
  const int32_t n_all_f = static_cast<int32_t>(all_f.size() / 3);
  HashGrid grid;
  build_tri_grid(all_v.data(), all_f.data(), n_all_f, band, &grid);

  std::vector<Vec3> acc(static_cast<size_t>(n_shell), {0.0, 0.0, 0.0});
  std::vector<int> cnt(static_cast<size_t>(n_shell), 0);

  auto add = [&](int32_t i, Vec3 d) {
    if (i < 0 || i >= n_shell) {
      return;
    }
    const double plen = length(d);
    if (plen > max_push && plen > 1.0e-18) {
      d = d * (max_push / plen);
    }
    acc[static_cast<size_t>(i)] += d;
    cnt[static_cast<size_t>(i)] += 1;
  };

  std::vector<int32_t> near;
  for (int32_t i = 0; i < n_shell; ++i) {
    const Vec3 p = load(xyz.data(), i);
    const Vec3 mn = {p.x - band, p.y - band, p.z - band};
    const Vec3 mx = {p.x + band, p.y + band, p.z + band};
    grid.query_aabb(mn, mx, near);
    for (int32_t t : near) {
      const int32_t *f = all_f.data() + 3 * t;
      if (f[0] == i || f[1] == i || f[2] == i) {
        continue;
      }
      const bool is_static = t >= n_sf;
      if (!is_static && !self_on) {
        continue;
      }
      if (!is_static) {
        bool ring = false;
        for (int k = 0; k < 3; ++k) {
          const int32_t fv = f[k];
          if (fv >= n_shell) {
            continue;
          }
          const auto &nb = s->adj[static_cast<size_t>(i)];
          if (std::binary_search(nb.begin(), nb.end(), fv)) {
            ring = true;
            break;
          }
        }
        if (ring) {
          continue;
        }
      }
      const Vec3 a = load(all_v.data(), f[0]);
      const Vec3 b = load(all_v.data(), f[1]);
      const Vec3 c = load(all_v.data(), f[2]);
      Vec3 n{};
      double sd = 0.0;
      const Vec3 q = closest_on_triangle(p, a, b, c, &n, &sd);
      const Vec3 dlt = p - q;
      const double dist = length(dlt);
      // Closed colliders have back-faces whose interior projection is the
      // far side of the body. Those would pull a surrounding garment through
      // the interior. Only act near this triangle.
      if (dist > band) {
        continue;
      }
      if (is_static) {
        const int32_t st = t - n_sf;
        Vec3 ns = (st >= 0 && st < static_cast<int32_t>(s->static_n.size()))
                      ? s->static_n[static_cast<size_t>(t - n_sf)]
                      : n;
        const double sdo = dot(p - a, ns);
        const bool interior =
            std::abs(std::abs(sdo) - dist) <= 1.0e-8 * std::max(1.0, dist);
        Vec3 corr = {0.0, 0.0, 0.0};
        if (interior) {
          if (sdo < gap) {
            corr = ns * (gap - sdo);
          }
        } else if (dist < gap && dist > 1.0e-12) {
          corr = dlt * ((gap - dist) / dist);
        }
        if (length2(corr) > 0.0) {
          add(i, corr);
        }
        continue;
      }
      if (dist >= gap) {
        continue;
      }
      Vec3 dir = dist > 1.0e-12 ? dlt * (1.0 / dist) : n;
      if (length2(dir) < 1.0e-16) {
        continue;
      }
      add(i, dir * (gap - dist));
    }
  }

  if (self_on) {
  for (const EdgeRef &e : s->shell_edges) {
    const Vec3 p1 = load(xyz.data(), e.a);
    const Vec3 q1 = load(xyz.data(), e.b);
    const Aabb box = tri_aabb(p1, q1, p1, gap);
    grid.query_aabb(box.mn, box.mx, near);
    for (int32_t t : near) {
      if (t == e.face) {
        continue;
      }
      const int32_t *f = all_f.data() + 3 * t;
      const int32_t ev[3][2] = {{f[0], f[1]}, {f[1], f[2]}, {f[2], f[0]}};
      for (auto uv : ev) {
        if (edge_in_tri(e.a, e.b, uv[0], uv[1], uv[1])) {
          continue;
        }
        if (e.a == uv[0] || e.a == uv[1] || e.b == uv[0] || e.b == uv[1]) {
          continue;
        }
        const Vec3 p2 = load(all_v.data(), uv[0]);
        const Vec3 q2 = load(all_v.data(), uv[1]);
        Vec3 c1{}, c2{};
        closest_on_segments(p1, q1, p2, q2, &c1, &c2);
        const Vec3 d = c1 - c2;
        const double dist = length(d);
        if (dist >= gap || dist < 1.0e-14) {
          continue;
        }
        const Vec3 dir = d * (1.0 / dist);
        const double push = 0.5 * (gap - dist);
        add(e.a, dir * push);
        add(e.b, dir * push);
      }
    }
  }
  }

  for (int32_t i = 0; i < n_shell; ++i) {
    if (cnt[static_cast<size_t>(i)] == 0) {
      continue;
    }
    store(xyz.data(), i,
          load(xyz.data(), i) +
              acc[static_cast<size_t>(i)] *
                  (1.0 / static_cast<double>(cnt[static_cast<size_t>(i)])));
  }
}

int32_t count_pairs(const double *verts, const int32_t *faces, int32_t n_faces,
                    int32_t n_shell_faces) {
  if (n_faces < 2) {
    return 0;
  }
  std::vector<Aabb> bb(static_cast<size_t>(n_faces));
  for (int32_t t = 0; t < n_faces; ++t) {
    const Vec3 a = load(verts, faces[3 * t + 0]);
    const Vec3 b = load(verts, faces[3 * t + 1]);
    const Vec3 c = load(verts, faces[3 * t + 2]);
    bb[static_cast<size_t>(t)] = tri_aabb(a, b, c, 1.0e-9);
  }
  int32_t count = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : count) schedule(dynamic)
#endif
  for (int32_t i = 0; i < n_faces; ++i) {
    const bool i_static = i >= n_shell_faces;
    const int32_t *fi = faces + 3 * i;
    const Vec3 a0 = load(verts, fi[0]);
    const Vec3 a1 = load(verts, fi[1]);
    const Vec3 a2 = load(verts, fi[2]);
    const Vec3 e[3][2] = {{a0, a1}, {a1, a2}, {a2, a0}};
    for (int32_t j = i + 1; j < n_faces; ++j) {
      if (i_static && j >= n_shell_faces) {
        continue;
      }
      const int32_t *fj = faces + 3 * j;
      if (share_vertex(fi[0], fi[1], fi[2], fj[0], fj[1], fj[2])) {
        continue;
      }
      const Aabb &bi = bb[static_cast<size_t>(i)];
      const Aabb &bj = bb[static_cast<size_t>(j)];
      if (bi.mx.x < bj.mn.x || bj.mx.x < bi.mn.x || bi.mx.y < bj.mn.y ||
          bj.mx.y < bi.mn.y || bi.mx.z < bj.mn.z || bj.mx.z < bi.mn.z) {
        continue;
      }
      const Vec3 b0 = load(verts, fj[0]);
      const Vec3 b1 = load(verts, fj[1]);
      const Vec3 b2 = load(verts, fj[2]);
      bool hit = false;
      for (int k = 0; k < 3 && !hit; ++k) {
        hit = edge_tri_hit(e[k][0], e[k][1], b0, b1, b2);
      }
      if (!hit) {
        const Vec3 f[3][2] = {{b0, b1}, {b1, b2}, {b2, b0}};
        for (int k = 0; k < 3 && !hit; ++k) {
          hit = edge_tri_hit(f[k][0], f[k][1], a0, a1, a2);
        }
      }
      if (hit) {
        count += 1;
      }
    }
  }
  return count;
}

void lerp_into(const std::vector<double> &a, const std::vector<double> &b,
               double t, std::vector<double> *out) {
  out->resize(a.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < static_cast<int>(a.size()); ++i) {
    (*out)[static_cast<size_t>(i)] =
        a[static_cast<size_t>(i)] * (1.0 - t) + b[static_cast<size_t>(i)] * t;
  }
}

} // namespace

void fail(Session *s, const char *message) {
  if (s != nullptr) {
    s->error = message != nullptr ? message : "";
  }
}

void clear_error(Session *s) {
  if (s != nullptr) {
    s->error.clear();
  }
}

int add_mesh(std::vector<double> &verts, std::vector<int32_t> &faces,
             const double *in_v, int32_t n_v, const int32_t *in_f, int32_t n_f,
             std::string *error) {
  if (n_v <= 0 || n_f <= 0 || in_v == nullptr || in_f == nullptr) {
    if (error) {
      *error = "mesh requires verts and faces";
    }
    return CPU_CONTACT_ERR_ARG;
  }
  if (!finite_triples(in_v, n_v)) {
    if (error) {
      *error = "verts must be finite";
    }
    return CPU_CONTACT_ERR_ARG;
  }
  if (!faces_ok(in_f, n_f, n_v)) {
    if (error) {
      *error = "face index out of range";
    }
    return CPU_CONTACT_ERR_ARG;
  }
  const int32_t off = static_cast<int32_t>(verts.size() / 3);
  verts.insert(verts.end(), in_v, in_v + static_cast<size_t>(n_v) * 3);
  faces.reserve(faces.size() + static_cast<size_t>(n_f) * 3);
  for (int32_t i = 0; i < n_f * 3; ++i) {
    faces.push_back(in_f[i] + off);
  }
  return CPU_CONTACT_OK;
}

void rebuild_topology(Session *s) {
  s->face_pre.clear();
  s->hinge_pre.clear();
  s->shell_edges.clear();
  s->lhs_valid = false;
  const int n = static_cast<int>(s->curr.size() / 3);
  s->mass.assign(static_cast<size_t>(n), 0.0);
  const int32_t n_faces = static_cast<int32_t>(s->faces.size() / 3);
  s->face_pre.reserve(static_cast<size_t>(n_faces));

  std::map<std::pair<int32_t, int32_t>, std::vector<int32_t>> edge_faces;
  for (int32_t t = 0; t < n_faces; ++t) {
    const int32_t v0 = s->faces[static_cast<size_t>(3 * t + 0)];
    const int32_t v1 = s->faces[static_cast<size_t>(3 * t + 1)];
    const int32_t v2 = s->faces[static_cast<size_t>(3 * t + 2)];
    const Vec3 p0 = load(s->rest.data(), v0);
    const Vec3 p1 = load(s->rest.data(), v1);
    const Vec3 p2 = load(s->rest.data(), v2);
    const Vec3 e1 = p1 - p0;
    const Vec3 e2 = p2 - p0;
    const Vec3 nrm = cross(e1, e2);
    const double area = 0.5 * length(nrm);
    if (!(area > 1.0e-10)) {
      continue;
    }
    // PPF compute_inv_rest: 3D edges in the tangent plane, then optional
    // UV rotation (orientation only; lengths stay 3D so F ≈ I at rest).
    const Vec3 t0 = normalize(e1);
    const Vec3 t1 = normalize(cross(nrm, e1));
    double d00 = dot(t0, e1);
    double d01 = dot(t0, e2);
    double d10 = dot(t1, e1);
    double d11 = dot(t1, e2);
    const size_t uvo = static_cast<size_t>(t) * 6;
    if (s->face_uv.size() >= uvo + 6) {
      const double pu = s->face_uv[uvo + 0];
      const double pv = s->face_uv[uvo + 1];
      const double du = s->face_uv[uvo + 2] - pu;
      const double dv = s->face_uv[uvo + 3] - pv;
      const double lu = std::sqrt(du * du + dv * dv);
      if (lu > 1.0e-12) {
        const double cx = du / lu;
        const double sx = dv / lu;
        const double n00 = cx * d00 - sx * d10;
        const double n01 = cx * d01 - sx * d11;
        const double n10 = sx * d00 + cx * d10;
        const double n11 = sx * d01 + cx * d11;
        d00 = n00;
        d01 = n01;
        d10 = n10;
        d11 = n11;
      }
    }
    double inv[2][2];
    if (!invert2(d00, d01, d10, d11, inv)) {
      continue;
    }
    FacePre fp{};
    fp.v[0] = v0;
    fp.v[1] = v1;
    fp.v[2] = v2;
    fp.area = area;
    fp.w = std::max(s->param.young_modulus, 1.0e-8) * area;
    for (int j = 0; j < 2; ++j) {
      fp.b[0][j] = -inv[0][j] - inv[1][j];
      fp.b[1][j] = inv[0][j];
      fp.b[2][j] = inv[1][j];
    }
    s->face_pre.push_back(fp);
    const double m = area / 3.0;
    s->mass[static_cast<size_t>(v0)] += m;
    s->mass[static_cast<size_t>(v1)] += m;
    s->mass[static_cast<size_t>(v2)] += m;

    const int32_t ev[3][2] = {{v0, v1}, {v1, v2}, {v2, v0}};
    for (auto uv : ev) {
      int32_t a = uv[0];
      int32_t b = uv[1];
      if (a > b) {
        std::swap(a, b);
      }
      edge_faces[{a, b}].push_back(t);
      s->shell_edges.push_back(EdgeRef{uv[0], uv[1], t});
    }
  }
  s->adj.assign(static_cast<size_t>(n), {});
  for (const EdgeRef &e : s->shell_edges) {
    s->adj[static_cast<size_t>(e.a)].push_back(e.b);
    s->adj[static_cast<size_t>(e.b)].push_back(e.a);
  }
  for (int i = 0; i < n; ++i) {
    auto &nb = s->adj[static_cast<size_t>(i)];
    std::sort(nb.begin(), nb.end());
    nb.erase(std::unique(nb.begin(), nb.end()), nb.end());
    if (!(s->mass[static_cast<size_t>(i)] > 0.0)) {
      s->mass[static_cast<size_t>(i)] = 1.0e-4;
    }
  }

  for (const auto &kv : edge_faces) {
    if (kv.second.size() != 2) {
      continue;
    }
    const int32_t t0 = kv.second[0];
    const int32_t t1 = kv.second[1];
    const int32_t i = kv.first.first;
    const int32_t j = kv.first.second;
    auto apex = [&](int32_t t) {
      const int32_t *f = s->faces.data() + 3 * t;
      for (int k = 0; k < 3; ++k) {
        if (f[k] != i && f[k] != j) {
          return f[k];
        }
      }
      return f[0];
    };
    const int32_t k = apex(t0);
    const int32_t l = apex(t1);
    const Vec3 origin = load(s->rest.data(), j);
    const Vec3 edge = load(s->rest.data(), i) - origin;
    const Vec3 to_k = load(s->rest.data(), k) - origin;
    const Vec3 to_l = load(s->rest.data(), l) - origin;
    const double edge_sq = length2(edge);
    const double twice_a1 = length(cross(edge, to_k));
    const double twice_a2 = length(cross(edge, to_l));
    const double scale = twice_a1 + twice_a2;
    if (!(edge_sq > 0.0) || !(scale > 0.0) || !(s->param.bend > 0.0)) {
      continue;
    }
    HingePre hp{};
    hp.v[0] = i;
    hp.v[1] = j;
    hp.v[2] = k;
    hp.v[3] = l;
    const double ck = -twice_a2 / scale;
    const double cl = -twice_a1 / scale;
    const Vec3 apexv = to_k * ck + to_l * cl;
    const double ci = -dot(apexv, edge) / edge_sq;
    hp.c[0] = ci;
    hp.c[1] = -(ci + ck + cl);
    hp.c[2] = ck;
    hp.c[3] = cl;
    const double hinge_area = 0.5 * scale;
    hp.w = s->param.bend / std::max(hinge_area, 1.0e-12);
    const Vec3 rp[4] = {edge, {0.0, 0.0, 0.0}, to_k, to_l};
    Vec3 centroid = {0.0, 0.0, 0.0};
    for (int q = 0; q < 4; ++q) {
      centroid += rp[q];
    }
    centroid = centroid * 0.25;
    hp.rest_vec = edge * ci + to_k * ck + to_l * cl;
    for (int q = 0; q < 4; ++q) {
      hp.rest_p[q] = rp[q] - centroid;
    }
    if (std::isfinite(hp.w) && hp.w > 0.0) {
      s->hinge_pre.push_back(hp);
    }
  }
}

void rebuild_lhs(Session *s) {
  const int n = static_cast<int>(s->curr.size() / 3);
  std::vector<Triplet> trips;
  trips.reserve(static_cast<size_t>(n) + s->face_pre.size() * 9 +
                s->hinge_pre.size() * 16 + s->stitches.size());
  const double inv_dt2 = 1.0 / (s->param.dt * s->param.dt);
  for (int i = 0; i < n; ++i) {
    trips.push_back(Triplet{i, i, s->mass[static_cast<size_t>(i)] * inv_dt2});
  }
  for (const FacePre &fp : s->face_pre) {
    double bt[2][3];
    for (int j = 0; j < 2; ++j) {
      for (int a = 0; a < 3; ++a) {
        bt[j][a] = fp.b[a][j];
      }
    }
    for (int a = 0; a < 3; ++a) {
      for (int b = 0; b < 3; ++b) {
        const double ke =
            fp.w * (fp.b[a][0] * fp.b[b][0] + fp.b[a][1] * fp.b[b][1]);
        trips.push_back(Triplet{fp.v[a], fp.v[b], ke});
      }
    }
    (void)bt;
  }
  for (const HingePre &hp : s->hinge_pre) {
    for (int a = 0; a < 4; ++a) {
      for (int b = 0; b < 4; ++b) {
        trips.push_back(
            Triplet{hp.v[a], hp.v[b], hp.w * hp.c[a] * hp.c[b]});
      }
    }
  }
  const double k = std::max(s->param.stitch_stiffness, 0.0);
  for (size_t p = 0; p + 1 < s->stitches.size(); p += 2) {
    const int i = s->stitches[p];
    const int j = s->stitches[p + 1];
    trips.push_back(Triplet{i, i, k});
    trips.push_back(Triplet{j, j, k});
    trips.push_back(Triplet{i, j, -k});
    trips.push_back(Triplet{j, i, -k});
  }
  for (const EdgeSpring &es : s->edge_springs) {
    trips.push_back(Triplet{es.i, es.i, k});
    trips.push_back(Triplet{es.j, es.j, k});
    trips.push_back(Triplet{es.i, es.j, -k});
    trips.push_back(Triplet{es.j, es.i, -k});
  }
  s->lhs.build(n, std::move(trips));
  s->lhs_valid = (n > 0);
  s->lhs_dt = s->param.dt;
}

int32_t count_intersections(const Session *s, const double *shell_xyz) {
  std::vector<double> all_v;
  std::vector<int32_t> all_f;
  int32_t n_shell_faces = 0;
  combined_mesh(s, shell_xyz, &all_v, &all_f, &n_shell_faces);
  int32_t count = count_pairs(all_v.data(), all_f.data(),
                              static_cast<int32_t>(all_f.size() / 3),
                              n_shell_faces);
  const int32_t n_shell = static_cast<int32_t>(s->curr.size() / 3);
  const int32_t nsf = static_cast<int32_t>(s->static_faces.size() / 3);
  for (int32_t i = 0; i < n_shell; ++i) {
    const Vec3 p = load(shell_xyz, i);
    for (int32_t t = 0; t < nsf; ++t) {
      const int32_t *f = s->static_faces.data() + 3 * t;
      const Vec3 a = load(s->static_verts.data(), f[0]);
      const Vec3 b = load(s->static_verts.data(), f[1]);
      const Vec3 c = load(s->static_verts.data(), f[2]);
      Vec3 n = (t < static_cast<int32_t>(s->static_n.size()))
                   ? s->static_n[static_cast<size_t>(t)]
                   : normalize(cross(b - a, c - a));
      const double sd = dot(p - a, n);
      if (sd >= 0.0) {
        continue;
      }
      Vec3 nn{};
      double sdc = 0.0;
      const Vec3 q = closest_on_triangle(p, a, b, c, &nn, &sdc);
      const double dist = length(p - q);
      const double near = std::max(4.0 * std::max(s->param.contact_gap, 1.0e-4),
                                   1.0e-3);
      if (dist > near) {
        continue;
      }
      if (std::abs(std::abs(sd) - dist) <= 1.0e-8 * std::max(1.0, dist)) {
        count += 1;
      }
    }
  }
  return count;
}

double measure_max_strain(const Session *s, const double *shell_xyz) {
  double best = 0.0;
  for (const FacePre &fp : s->face_pre) {
    Mat32 f{};
    double smax = 1.0;
    face_deformation(shell_xyz, fp, &f, &smax);
    best = std::max(best, std::max(0.0, smax - 1.0));
  }
  return best;
}

int step_frames(Session *s, int32_t n_frames, CpuContactReport *report) {
  if (s->curr.empty()) {
    fail(s, "add_shell before step");
    return CPU_CONTACT_ERR_STATE;
  }
  if (s->face_pre.empty() || !s->lhs_valid || s->lhs_dt != s->param.dt) {
    rebuild_topology(s);
    rebuild_lhs(s);
  }
  orient_static(s);
  int32_t advanced = 0;
  int32_t rejected = 0;
  const int32_t n = static_cast<int32_t>(s->curr.size() / 3);
  for (int32_t f = 0; f < n_frames; ++f) {
    std::vector<double> y(s->curr.size());
    const double dt = s->param.dt;
    const double drag = std::max(0.0, s->param.air_drag);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int32_t i = 0; i < n; ++i) {
      Vec3 x = load(s->curr.data(), i);
      Vec3 p = load(s->prev.data(), i);
      Vec3 v = (x - p) * (1.0 / dt);
      v = v * (1.0 / (1.0 + drag * dt));
      Vec3 g = {s->param.gravity[0], s->param.gravity[1], s->param.gravity[2]};
      store(y.data(), i, x + v * dt + g * (dt * dt));
    }
    if (s->carry_pending) {
      std::vector<double> before = s->curr;
      apply_static_carry(s, s->curr);
      for (size_t k = 0; k < y.size(); ++k) {
        y[k] += s->curr[k] - before[k];
      }
      orient_static(s, true);
    }
    std::vector<double> x_pd = s->curr;
    pd_step(s, y, x_pd);
    for (double &c : x_pd) {
      if (!std::isfinite(c)) {
        fail(s, "non-finite state");
        return CPU_CONTACT_ERR_INTERNAL;
      }
    }

    const int32_t n0 = count_intersections(s, s->curr.data());
    std::vector<double> x_try = x_pd;
    int32_t n_try = count_intersections(s, x_try.data());
    if (n_try > n0) {
      x_try = s->curr;
      double lo = 0.0;
      double hi = 1.0;
      std::vector<double> mid;
      for (int k = 0; k < 8; ++k) {
        const double a = 0.5 * (lo + hi);
        lerp_into(s->curr, x_pd, a, &mid);
        if (count_intersections(s, mid.data()) > n0) {
          hi = a;
        } else {
          lo = a;
          x_try = mid;
        }
      }
    }
    contact_project(s, x_try);
    project_strain(s, x_try);
    contact_project(s, x_try);
    const int32_t n1 = count_intersections(s, x_try.data());
    // Clean start: refuse a new intersection. Already-intersecting
    // garments (worn clothes) still advance after contact.
    // If STATIC just moved, the collider may have entered the cloth;
    // rejecting would leave the garment behind the body.
    if (n0 == 0 && n1 > 0 && !s->static_moved) {
      rejected += 1;
      continue;
    }
    s->static_moved = false;
    s->prev.swap(s->curr);
    s->curr.swap(x_try);
    s->time += dt;
    s->frame += 1;
    advanced += 1;
  }
  if (report != nullptr) {
    report->frames_advanced = advanced;
    report->frames_rejected = rejected;
    report->physics_implemented = 1;
    report->intersection_count = count_intersections(s, s->curr.data());
    report->time = s->time;
    report->max_strain = measure_max_strain(s, s->curr.data());
  }
  clear_error(s);
  return CPU_CONTACT_OK;
}

int update_static(Session *s, const double *verts, int32_t n_verts) {
  if (s->static_verts.empty()) {
    fail(s, "add_static before update_static");
    return CPU_CONTACT_ERR_STATE;
  }
  const int32_t have = static_cast<int32_t>(s->static_verts.size() / 3);
  if (n_verts != have || verts == nullptr) {
    fail(s, "update_static vert count must match add_static");
    return CPU_CONTACT_ERR_ARG;
  }
  for (int32_t i = 0; i < n_verts * 3; ++i) {
    if (!std::isfinite(verts[i])) {
      fail(s, "update_static verts must be finite");
      return CPU_CONTACT_ERR_ARG;
    }
  }
  s->static_prev = s->static_verts;
  s->static_verts.assign(verts, verts + static_cast<size_t>(n_verts) * 3);
  s->static_moved = true;
  s->carry_pending = true;
  orient_static(s, true);
  clear_error(s);
  return CPU_CONTACT_OK;
}

} // namespace ccs
