// File: test_solver.cpp
// License: Apache-2.0

#include "cpu_contact/cpu_contact.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

void expect(bool cond, const char *what) {
  if (cond) {
    return;
  }
  std::fprintf(stderr, "FAIL: %s\n", what);
  std::exit(1);
}

double dist(const double *a, const double *b) {
  const double dx = a[0] - b[0];
  const double dy = a[1] - b[1];
  const double dz = a[2] - b[2];
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

} // namespace

int main() {
  expect(cpu_contact_version() != nullptr, "version");
  const uint32_t caps = cpu_contact_capabilities();
  expect((caps & CPU_CONTACT_CAP_SHELL) != 0, "cap shell");
  expect((caps & CPU_CONTACT_CAP_STATIC) != 0, "cap static");
  expect((caps & CPU_CONTACT_CAP_STITCH) != 0, "cap stitch");
  expect((caps & CPU_CONTACT_CAP_ELASTIC) != 0, "cap elastic");
  expect((caps & CPU_CONTACT_CAP_CONTACT) != 0, "cap contact");
  expect((caps & CPU_CONTACT_CAP_STRAIN_LIMIT) != 0, "cap strain");

  {
    CpuContact *s = cpu_contact_create();
    expect(s != nullptr, "create");
    const double verts[] = {0, 0, 0, 0.1, 0, 0, 0, 0.1, 0, 0.1, 0.1, 0};
    const int32_t faces[] = {0, 1, 2, 1, 3, 2};
    expect(cpu_contact_add_shell(s, verts, 4, faces, 2) == CPU_CONTACT_OK,
           "add_shell");
    CpuContactParam p{};
    expect(cpu_contact_param_default(&p) == CPU_CONTACT_OK, "param_default");
    p.gravity[0] = p.gravity[1] = p.gravity[2] = 0.0;
    expect(cpu_contact_set_param(s, &p) == CPU_CONTACT_OK, "set_param");
    CpuContactReport r{};
    expect(cpu_contact_step(s, 5, &r) == CPU_CONTACT_OK, "step rest");
    expect(r.physics_implemented == 1, "physics flag");
    double out[12];
    expect(cpu_contact_fetch(s, out, 4) == CPU_CONTACT_OK, "fetch");
    for (int i = 0; i < 12; ++i) {
      expect(std::fabs(out[i] - verts[i]) < 1.0e-8, "rest pose");
    }
    cpu_contact_destroy(s);
  }

  {
    CpuContact *s = cpu_contact_create();
    const double verts[] = {0, 0, 0, 0.1, 0, 0, 0, 0, 0.1,
                            1, 0, 0, 1.1, 0, 0, 1, 0, 0.1};
    const int32_t faces[] = {0, 1, 2, 3, 4, 5};
    expect(cpu_contact_add_shell(s, verts, 6, faces, 2) == CPU_CONTACT_OK,
           "stitch shell");
    const int32_t stitch[] = {1, 3};
    expect(cpu_contact_set_stitches(s, stitch, 1) == CPU_CONTACT_OK, "stitch");
    CpuContactParam p{};
    cpu_contact_param_default(&p);
    p.gravity[0] = p.gravity[1] = p.gravity[2] = 0.0;
    p.stitch_stiffness = 500.0;
    p.max_iters = 25;
    cpu_contact_set_param(s, &p);
    const double before = dist(verts + 3, verts + 9);
    CpuContactReport r{};
    expect(cpu_contact_step(s, 20, &r) == CPU_CONTACT_OK, "step stitch");
    double out[18];
    cpu_contact_fetch(s, out, 6);
    const double after = dist(out + 3, out + 9);
    expect(after < before * 0.5, "stitch closed");
    cpu_contact_destroy(s);
  }

  {
    CpuContact *s = cpu_contact_create();
    const double verts[] = {0, 0, 0, 0.1, 0, 0, 0, 0, 0.1, 0.1, 0, 0.1};
    const int32_t faces[] = {0, 1, 2, 1, 3, 2};
    cpu_contact_add_shell(s, verts, 4, faces, 2);
    const int32_t stitch[] = {0, 3};
    cpu_contact_set_stitches(s, stitch, 1);
    CpuContactParam p{};
    cpu_contact_param_default(&p);
    p.gravity[0] = p.gravity[1] = p.gravity[2] = 0.0;
    p.strain_limit = 0.05;
    p.stitch_stiffness = 2000.0;
    p.young_modulus = 20.0;
    p.max_iters = 30;
    cpu_contact_set_param(s, &p);
    CpuContactReport r{};
    expect(cpu_contact_step(s, 15, &r) == CPU_CONTACT_OK, "step strain");
    expect(r.max_strain <= 0.08, "strain limited");
    cpu_contact_destroy(s);
  }

  {
    CpuContact *s = cpu_contact_create();
    const double cloth[] = {0.0, 0.4, 0.0, 0.2, 0.4, 0.0, 0.0, 0.4, 0.2,
                            0.2, 0.4, 0.2};
    const int32_t cf[] = {0, 1, 2, 1, 3, 2};
    const double body[] = {-1.0, 0.0, -1.0, 1.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    const int32_t bf[] = {0, 1, 2};
    cpu_contact_add_shell(s, cloth, 4, cf, 2);
    cpu_contact_add_static(s, body, 3, bf, 1);
    CpuContactParam p{};
    cpu_contact_param_default(&p);
    p.contact_gap = 0.002;
    p.air_drag = 2.0;
    p.max_iters = 15;
    cpu_contact_set_param(s, &p);
    CpuContactReport r{};
    expect(cpu_contact_step(s, 40, &r) == CPU_CONTACT_OK, "step floor");
    double out[12];
    cpu_contact_fetch(s, out, 4);
    for (int i = 0; i < 4; ++i) {
      expect(out[3 * i + 1] > -0.02, "above floor");
    }
    expect(r.intersection_count == 0, "floor no intersect");
    cpu_contact_destroy(s);
  }

  {
    CpuContact *s = cpu_contact_create();
    const double verts[] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0.2, 0.2, -0.5,
                            0.2, 0.2, 0.5, 0.8, 0.2, 0};
    const int32_t faces[] = {0, 1, 2, 3, 4, 5};
    cpu_contact_add_shell(s, verts, 6, faces, 2);
    expect(cpu_contact_intersection_count(s) > 0, "detect pierce");
    cpu_contact_destroy(s);
  }

  {
    CpuContact *s = cpu_contact_create();
    const double verts[] = {0, 0, 0, 0.2, 0, 0, 0, 0, 0.2};
    const int32_t faces[] = {0, 1, 2};
    expect(cpu_contact_add_shell(s, verts, 3, faces, 1) == CPU_CONTACT_OK,
           "spring shell");
    const int32_t pair[] = {0, 1};
    const double rest[] = {0.10};
    expect(cpu_contact_set_edge_springs(s, pair, rest, 1) == CPU_CONTACT_OK,
           "edge spring");
    expect(cpu_contact_n_edge_springs(s) == 1, "n springs");
    CpuContactParam p{};
    cpu_contact_param_default(&p);
    p.gravity[0] = p.gravity[1] = p.gravity[2] = 0.0;
    p.stitch_stiffness = 800.0;
    p.young_modulus = 5.0;
    p.bend = 0.0;
    cpu_contact_set_param(s, &p);
    const double before = dist(verts, verts + 3);
    CpuContactReport r{};
    expect(cpu_contact_step(s, 20, &r) == CPU_CONTACT_OK, "step spring");
    double out[9];
    cpu_contact_fetch(s, out, 3);
    const double after = dist(out, out + 3);
    expect(after < before, "spring shortened");
    expect(std::fabs(after - 0.10) < 0.04, "spring near rest");
    cpu_contact_destroy(s);
  }

  {
    CpuContact *s = cpu_contact_create();
    const double cloth[] = {0, 0.3, 0, 0.1, 0.3, 0, 0, 0.3, 0.1};
    const int32_t cf[] = {0, 1, 2};
    const double body[] = {-1, 0, -1, 1, 0, -1, 0, 0, 1};
    const int32_t bf[] = {0, 1, 2};
    cpu_contact_add_shell(s, cloth, 3, cf, 1);
    cpu_contact_add_static(s, body, 3, bf, 1);
    const double body2[] = {-1, 0.05, -1, 1, 0.05, -1, 0, 0.05, 1};
    expect(cpu_contact_update_static(s, body2, 3) == CPU_CONTACT_OK,
           "update_static");
    expect(cpu_contact_update_static(s, body2, 2) == CPU_CONTACT_ERR_ARG,
           "update count mismatch");
    cpu_contact_destroy(s);
  }

  {
    // Cloth tetra surrounding a smaller body tetra (worn-garment COM).
    // Contact must push outward, not suck the cloth into the body.
    CpuContact *s = cpu_contact_create();
    const double cloth[] = {0.14, 0.14, 0.14, 0.14, -0.14, -0.14, -0.14, 0.14,
                            -0.14, -0.14, -0.14, 0.14};
    const int32_t cf[] = {0, 1, 2, 0, 3, 1, 0, 2, 3, 1, 3, 2};
    const double body[] = {0.15, 0.15, 0.15, 0.15, -0.15, -0.15,
                           -0.15, 0.15, -0.15, -0.15, -0.15, 0.15};
    const int32_t bf[] = {0, 1, 2, 0, 3, 1, 0, 2, 3, 1, 3, 2};
    expect(cpu_contact_add_shell(s, cloth, 4, cf, 4) == CPU_CONTACT_OK,
           "wrap shell");
    expect(cpu_contact_add_static(s, body, 4, bf, 4) == CPU_CONTACT_OK,
           "wrap static");
    CpuContactParam p{};
    cpu_contact_param_default(&p);
    p.gravity[0] = p.gravity[1] = p.gravity[2] = 0.0;
    p.contact_gap = 0.01;
    p.contact_self = 0;
    p.air_drag = 4.0;
    p.max_iters = 12;
    p.bend = 0.0;
    expect(cpu_contact_set_param(s, &p) == CPU_CONTACT_OK, "wrap param");
    CpuContactReport r{};
    expect(cpu_contact_step(s, 8, &r) == CPU_CONTACT_OK, "wrap step");
    double out[12];
    expect(cpu_contact_fetch(s, out, 4) == CPU_CONTACT_OK, "wrap fetch");
    std::printf("wrap isect=%d strain=%.4f adv=%d rej=%d\n",
                r.intersection_count, r.max_strain, r.frames_advanced,
                r.frames_rejected);
    for (int i = 0; i < 4; ++i) {
      const double r0 = std::sqrt(cloth[3 * i] * cloth[3 * i] +
                                  cloth[3 * i + 1] * cloth[3 * i + 1] +
                                  cloth[3 * i + 2] * cloth[3 * i + 2]);
      const double r1 = std::sqrt(out[3 * i] * out[3 * i] +
                                  out[3 * i + 1] * out[3 * i + 1] +
                                  out[3 * i + 2] * out[3 * i + 2]);
      std::printf("wrap v%d r0=%.4f r1=%.4f xyz=(%.3f %.3f %.3f)\n", i, r0, r1,
                  out[3 * i], out[3 * i + 1], out[3 * i + 2]);
      expect(r1 + 1.0e-4 >= r0 * 0.85, "not sucked inward");
    }
    cpu_contact_destroy(s);
  }

  {
    // Nearby cloth must inherit STATIC motion (follow), not stay behind.
    CpuContact *s = cpu_contact_create();
    const double cloth[] = {-0.05, 0.004, -0.05, 0.05, 0.004, -0.05, 0.0,
                            0.004, 0.05};
    const int32_t cf[] = {0, 1, 2};
    const double body0[] = {-1, 0, -1, 1, 0, -1, 0, 0, 1};
    const int32_t bf[] = {0, 1, 2};
    expect(cpu_contact_add_shell(s, cloth, 3, cf, 1) == CPU_CONTACT_OK,
           "follow shell");
    expect(cpu_contact_add_static(s, body0, 3, bf, 1) == CPU_CONTACT_OK,
           "follow static");
    CpuContactParam p{};
    cpu_contact_param_default(&p);
    p.gravity[0] = p.gravity[1] = p.gravity[2] = 0.0;
    p.contact_gap = 0.002;
    p.contact_self = 0;
    p.air_drag = 2.0;
    p.max_iters = 8;
    p.bend = 0.0;
    expect(cpu_contact_set_param(s, &p) == CPU_CONTACT_OK, "follow param");
    CpuContactReport r{};
    expect(cpu_contact_step(s, 1, &r) == CPU_CONTACT_OK, "follow settle");
    double mid[9];
    cpu_contact_fetch(s, mid, 3);
    std::printf("follow settle y=%.4f %.4f %.4f isect=%d\n", mid[1], mid[4],
                mid[7], r.intersection_count);
    const double body1[] = {-1, 0.01, -1, 1, 0.01, -1, 0, 0.01, 1};
    expect(cpu_contact_update_static(s, body1, 3) == CPU_CONTACT_OK,
           "follow lift");
    expect(cpu_contact_step(s, 1, &r) == CPU_CONTACT_OK, "follow step");
    double out[9];
    expect(cpu_contact_fetch(s, out, 3) == CPU_CONTACT_OK, "follow fetch");
    std::printf("follow after y=%.4f %.4f %.4f isect=%d adv=%d rej=%d\n", out[1],
                out[4], out[7], r.intersection_count, r.frames_advanced,
                r.frames_rejected);
    for (int i = 0; i < 3; ++i) {
      expect(out[3 * i + 1] > 0.007, "cloth followed lift");
    }
    cpu_contact_destroy(s);
  }

  std::printf("ok\n");
  return 0;
}
