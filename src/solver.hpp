// File: solver.hpp
// License: Apache-2.0

#ifndef CPU_CONTACT_SOLVER_HPP
#define CPU_CONTACT_SOLVER_HPP

#include "cpu_contact/cpu_contact.h"
#include "geom.hpp"

#include <string>
#include <vector>

namespace ccs {

struct FacePre {
  int v[3];
  double w;
  double area;
  double b[3][2];
};

struct HingePre {
  int v[4];
  double w;
  double c[4];
  Vec3 rest_vec;
  Vec3 rest_p[4];
};

struct EdgeRef {
  int32_t a, b;
  int32_t face;
};

struct EdgeSpring {
  int32_t i, j;
  double l0;
};

struct Session {
  std::vector<double> rest;
  std::vector<double> curr;
  std::vector<double> prev;
  std::vector<int32_t> faces;
  std::vector<double> static_verts;
  std::vector<double> static_prev;
  std::vector<int32_t> static_faces;
  std::vector<Vec3> static_n;
  std::vector<int32_t> stitches;
  std::vector<EdgeSpring> edge_springs;
  std::vector<double> face_uv; /* 6 * n_faces, empty if unused */
  CpuContactParam param{};
  int32_t frame = 0;
  double time = 0.0;
  std::string error;

  std::vector<FacePre> face_pre;
  std::vector<HingePre> hinge_pre;
  std::vector<double> mass;
  std::vector<EdgeRef> shell_edges;
  std::vector<std::vector<int32_t>> adj;
  SpMat lhs;
  bool lhs_valid = false;
  double lhs_dt = -1.0;
  bool static_moved = false;
  bool carry_pending = false;
};

void fail(Session *s, const char *message);
void clear_error(Session *s);

int add_mesh(std::vector<double> &verts, std::vector<int32_t> &faces,
             const double *in_v, int32_t n_v, const int32_t *in_f, int32_t n_f,
             std::string *error);

void rebuild_topology(Session *s);
void rebuild_lhs(Session *s);
int update_static(Session *s, const double *verts, int32_t n_verts);

int step_frames(Session *s, int32_t n_frames, CpuContactReport *report);
int32_t count_intersections(const Session *s, const double *shell_xyz);
double measure_max_strain(const Session *s, const double *shell_xyz);

} // namespace ccs

#endif
