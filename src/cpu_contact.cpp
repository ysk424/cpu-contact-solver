// File: cpu_contact.cpp
// License: Apache-2.0

#include "cpu_contact/cpu_contact.h"
#include "solver.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <cmath>
#include <cstring>

namespace {

constexpr char kVersion[] = "0.3.3";

ccs::Session *as(CpuContact *solver) {
  return reinterpret_cast<ccs::Session *>(solver);
}

const ccs::Session *as(const CpuContact *solver) {
  return reinterpret_cast<const ccs::Session *>(solver);
}

} // namespace

extern "C" {

const char *cpu_contact_version(void) { return kVersion; }

void cpu_contact_version_components(int32_t *major, int32_t *minor,
                                    int32_t *patch) {
  if (major) {
    *major = CPU_CONTACT_VERSION_MAJOR;
  }
  if (minor) {
    *minor = CPU_CONTACT_VERSION_MINOR;
  }
  if (patch) {
    *patch = CPU_CONTACT_VERSION_PATCH;
  }
}

uint32_t cpu_contact_capabilities(void) {
  uint32_t caps = CPU_CONTACT_CAP_SHELL | CPU_CONTACT_CAP_STATIC |
                  CPU_CONTACT_CAP_STITCH | CPU_CONTACT_CAP_ELASTIC |
                  CPU_CONTACT_CAP_CONTACT | CPU_CONTACT_CAP_STRAIN_LIMIT;
#ifdef _OPENMP
  caps |= CPU_CONTACT_CAP_OPENMP;
#endif
  return caps;
}

void cpu_contact_set_threads(int32_t n) {
#ifdef _OPENMP
  if (n > 0) {
    omp_set_num_threads(n);
  }
#else
  (void)n;
#endif
}

int32_t cpu_contact_get_threads(void) {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}

int cpu_contact_param_default(CpuContactParam *param) {
  if (param == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  std::memset(param, 0, sizeof(*param));
  param->size = static_cast<uint32_t>(sizeof(CpuContactParam));
  param->max_iters = 20;
  param->dt = 0.01;
  param->young_modulus = 100.0;
  param->bend = 1.0;
  param->strain_limit = 0.05;
  param->air_drag = 0.0;
  param->stitch_stiffness = 100.0;
  param->contact_gap = 0.001;
  param->gravity[0] = 0.0;
  param->gravity[1] = -9.8;
  param->gravity[2] = 0.0;
  param->contact_self = 1;
  return CPU_CONTACT_OK;
}

CpuContact *cpu_contact_create(void) {
  try {
    auto *s = new ccs::Session();
    cpu_contact_param_default(&s->param);
    return reinterpret_cast<CpuContact *>(s);
  } catch (...) {
    return nullptr;
  }
}

void cpu_contact_destroy(CpuContact *solver) { delete as(solver); }

const char *cpu_contact_last_error(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  if (s == nullptr || s->error.empty()) {
    return "";
  }
  return s->error.c_str();
}

int cpu_contact_add_shell(CpuContact *solver, const double *verts,
                          int32_t n_verts, const int32_t *faces,
                          int32_t n_faces) {
  ccs::Session *s = as(solver);
  if (s == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  const int rc =
      ccs::add_mesh(s->rest, s->faces, verts, n_verts, faces, n_faces, &s->error);
  if (rc != CPU_CONTACT_OK) {
    return rc;
  }
  s->curr = s->rest;
  s->prev = s->rest;
  s->stitches.clear();
  s->edge_springs.clear();
  s->face_uv.clear();
  s->lhs_valid = false;
  s->static_n.clear();
  ccs::rebuild_topology(s);
  ccs::clear_error(s);
  return CPU_CONTACT_OK;
}

int cpu_contact_add_static(CpuContact *solver, const double *verts,
                           int32_t n_verts, const int32_t *faces,
                           int32_t n_faces) {
  ccs::Session *s = as(solver);
  if (s == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  const int rc = ccs::add_mesh(s->static_verts, s->static_faces, verts, n_verts,
                               faces, n_faces, &s->error);
  if (rc != CPU_CONTACT_OK) {
    return rc;
  }
  s->static_n.clear();
  s->static_prev = s->static_verts;
  ccs::clear_error(s);
  return CPU_CONTACT_OK;
}

int cpu_contact_set_stitches(CpuContact *solver, const int32_t *pairs,
                             int32_t n_pairs) {
  ccs::Session *s = as(solver);
  if (s == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  if (s->curr.empty()) {
    ccs::fail(s, "add_shell before set_stitches");
    return CPU_CONTACT_ERR_STATE;
  }
  if (n_pairs < 0) {
    ccs::fail(s, "stitch count must be >= 0");
    return CPU_CONTACT_ERR_ARG;
  }
  if (n_pairs == 0) {
    s->stitches.clear();
    s->lhs_valid = false;
    ccs::clear_error(s);
    return CPU_CONTACT_OK;
  }
  if (pairs == nullptr) {
    ccs::fail(s, "stitch pairs pointer is null");
    return CPU_CONTACT_ERR_ARG;
  }
  const int32_t n_verts = static_cast<int32_t>(s->curr.size() / 3);
  for (int32_t i = 0; i < n_pairs * 2; ++i) {
    if (pairs[i] < 0 || pairs[i] >= n_verts) {
      ccs::fail(s, "stitch index out of range");
      return CPU_CONTACT_ERR_ARG;
    }
  }
  s->stitches.assign(pairs, pairs + static_cast<size_t>(n_pairs) * 2);
  s->lhs_valid = false;
  ccs::clear_error(s);
  return CPU_CONTACT_OK;
}

int cpu_contact_set_edge_springs(CpuContact *solver, const int32_t *pairs,
                                 const double *rest_lengths, int32_t n_springs) {
  ccs::Session *s = as(solver);
  if (s == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  if (s->curr.empty()) {
    ccs::fail(s, "add_shell before set_edge_springs");
    return CPU_CONTACT_ERR_STATE;
  }
  if (n_springs < 0) {
    ccs::fail(s, "spring count must be >= 0");
    return CPU_CONTACT_ERR_ARG;
  }
  if (n_springs == 0) {
    s->edge_springs.clear();
    s->lhs_valid = false;
    ccs::clear_error(s);
    return CPU_CONTACT_OK;
  }
  if (pairs == nullptr || rest_lengths == nullptr) {
    ccs::fail(s, "edge spring pointers are null");
    return CPU_CONTACT_ERR_ARG;
  }
  const int32_t n_verts = static_cast<int32_t>(s->curr.size() / 3);
  s->edge_springs.clear();
  s->edge_springs.reserve(static_cast<size_t>(n_springs));
  for (int32_t p = 0; p < n_springs; ++p) {
    const int32_t i = pairs[2 * p];
    const int32_t j = pairs[2 * p + 1];
    if (i < 0 || j < 0 || i >= n_verts || j >= n_verts || i == j) {
      ccs::fail(s, "edge spring index out of range");
      return CPU_CONTACT_ERR_ARG;
    }
    double l0 = rest_lengths[p];
    if (!(l0 > 0.0)) {
      const ccs::Vec3 a = ccs::load(s->curr.data(), i);
      const ccs::Vec3 b = ccs::load(s->curr.data(), j);
      l0 = ccs::length(b - a);
    }
    if (!(l0 > 0.0) || !std::isfinite(l0)) {
      continue;
    }
    s->edge_springs.push_back(ccs::EdgeSpring{i, j, l0});
  }
  s->lhs_valid = false;
  ccs::clear_error(s);
  return CPU_CONTACT_OK;
}

int cpu_contact_set_face_uv(CpuContact *solver, const double *uv,
                            int32_t n_faces) {
  ccs::Session *s = as(solver);
  if (s == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  const int32_t have = static_cast<int32_t>(s->faces.size() / 3);
  if (have == 0) {
    ccs::fail(s, "add_shell before set_face_uv");
    return CPU_CONTACT_ERR_STATE;
  }
  if (n_faces != have || uv == nullptr) {
    ccs::fail(s, "face UV count must match SHELL faces");
    return CPU_CONTACT_ERR_ARG;
  }
  for (int32_t i = 0; i < n_faces * 6; ++i) {
    if (!std::isfinite(uv[i])) {
      ccs::fail(s, "face UV must be finite");
      return CPU_CONTACT_ERR_ARG;
    }
  }
  s->face_uv.assign(uv, uv + static_cast<size_t>(n_faces) * 6);
  s->lhs_valid = false;
  ccs::rebuild_topology(s);
  ccs::clear_error(s);
  return CPU_CONTACT_OK;
}

int cpu_contact_update_static(CpuContact *solver, const double *verts,
                              int32_t n_verts) {
  ccs::Session *s = as(solver);
  if (s == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  return ccs::update_static(s, verts, n_verts);
}

int cpu_contact_set_param(CpuContact *solver, const CpuContactParam *param) {
  ccs::Session *s = as(solver);
  if (s == nullptr || param == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  if (param->size != sizeof(CpuContactParam)) {
    ccs::fail(s, "CpuContactParam.size mismatch");
    return CPU_CONTACT_ERR_ARG;
  }
  if (!(param->dt > 0.0) || !std::isfinite(param->dt) ||
      !std::isfinite(param->young_modulus) || !std::isfinite(param->bend) ||
      !std::isfinite(param->strain_limit) || param->strain_limit < 0.0 ||
      !std::isfinite(param->air_drag) ||
      !std::isfinite(param->stitch_stiffness) ||
      !std::isfinite(param->contact_gap) || param->contact_gap < 0.0 ||
      !std::isfinite(param->gravity[0]) || !std::isfinite(param->gravity[1]) ||
      !std::isfinite(param->gravity[2]) || param->max_iters < 1) {
    ccs::fail(s, "param values invalid");
    return CPU_CONTACT_ERR_ARG;
  }
  const bool topo = s->param.young_modulus != param->young_modulus ||
                    s->param.bend != param->bend;
  s->param = *param;
  s->lhs_valid = false;
  if (topo && !s->curr.empty()) {
    ccs::rebuild_topology(s);
  }
  ccs::clear_error(s);
  return CPU_CONTACT_OK;
}

int cpu_contact_get_param(const CpuContact *solver, CpuContactParam *param) {
  const ccs::Session *s = as(solver);
  if (s == nullptr || param == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  *param = s->param;
  param->size = static_cast<uint32_t>(sizeof(CpuContactParam));
  return CPU_CONTACT_OK;
}

int cpu_contact_step(CpuContact *solver, int32_t n_frames,
                     CpuContactReport *report) {
  ccs::Session *s = as(solver);
  if (s == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  if (n_frames < 0) {
    ccs::fail(s, "n_frames must be >= 0");
    return CPU_CONTACT_ERR_ARG;
  }
  return ccs::step_frames(s, n_frames, report);
}

int cpu_contact_fetch(const CpuContact *solver, double *out_verts,
                      int32_t n_verts) {
  const ccs::Session *s = as(solver);
  if (s == nullptr || out_verts == nullptr) {
    return CPU_CONTACT_ERR_ARG;
  }
  if (s->curr.empty()) {
    return CPU_CONTACT_ERR_STATE;
  }
  const int32_t have = static_cast<int32_t>(s->curr.size() / 3);
  if (n_verts != have) {
    return CPU_CONTACT_ERR_OVERFLOW;
  }
  std::memcpy(out_verts, s->curr.data(), s->curr.size() * sizeof(double));
  return CPU_CONTACT_OK;
}

int32_t cpu_contact_intersection_count(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  if (s == nullptr || s->curr.empty()) {
    return 0;
  }
  return ccs::count_intersections(s, s->curr.data());
}

double cpu_contact_max_strain(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  if (s == nullptr || s->face_pre.empty()) {
    return 0.0;
  }
  return ccs::measure_max_strain(s, s->curr.data());
}

int32_t cpu_contact_n_verts(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  return s ? static_cast<int32_t>(s->curr.size() / 3) : 0;
}

int32_t cpu_contact_n_faces(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  return s ? static_cast<int32_t>(s->faces.size() / 3) : 0;
}

int32_t cpu_contact_n_static_verts(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  return s ? static_cast<int32_t>(s->static_verts.size() / 3) : 0;
}

int32_t cpu_contact_n_static_faces(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  return s ? static_cast<int32_t>(s->static_faces.size() / 3) : 0;
}

int32_t cpu_contact_n_stitches(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  return s ? static_cast<int32_t>(s->stitches.size() / 2) : 0;
}

int32_t cpu_contact_n_edge_springs(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  return s ? static_cast<int32_t>(s->edge_springs.size()) : 0;
}

int32_t cpu_contact_frame(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  return s ? s->frame : 0;
}

double cpu_contact_time(const CpuContact *solver) {
  const ccs::Session *s = as(solver);
  return s ? s->time : 0.0;
}

} // extern "C"
