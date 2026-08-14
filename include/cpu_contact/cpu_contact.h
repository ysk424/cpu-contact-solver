/* File: cpu_contact.h
 * License: Apache-2.0
 *
 * OpenMP contact solver: SHELL + STATIC only. No pins, no renderer.
 * PPF alternative with a reduced spec. C ABI for a later host extension.
 */
#ifndef CPU_CONTACT_H
#define CPU_CONTACT_H

#include <stdint.h>

#ifdef _WIN32
#ifdef CPU_CONTACT_BUILD
#define CPU_CONTACT_API __declspec(dllexport)
#else
#define CPU_CONTACT_API __declspec(dllimport)
#endif
#else
#define CPU_CONTACT_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

#define CPU_CONTACT_VERSION_MAJOR 0
#define CPU_CONTACT_VERSION_MINOR 3
#define CPU_CONTACT_VERSION_PATCH 3

enum {
  CPU_CONTACT_OK = 0,
  CPU_CONTACT_ERR_ARG = 1,
  CPU_CONTACT_ERR_STATE = 2,
  CPU_CONTACT_ERR_OVERFLOW = 3,
  CPU_CONTACT_ERR_INTERNAL = 4
};

enum {
  CPU_CONTACT_CAP_SHELL = 1u << 0,
  CPU_CONTACT_CAP_STATIC = 1u << 1,
  CPU_CONTACT_CAP_STITCH = 1u << 2,
  CPU_CONTACT_CAP_OPENMP = 1u << 3,
  CPU_CONTACT_CAP_ELASTIC = 1u << 4,
  CPU_CONTACT_CAP_CONTACT = 1u << 5,
  CPU_CONTACT_CAP_STRAIN_LIMIT = 1u << 6
};

typedef struct CpuContact CpuContact;

/* Units: meters, seconds. Gravity default is Y-down like PPF examples.
 * Host chooses the up axis; the solver does not convert. */
typedef struct CpuContactParam {
  uint32_t size;
  int32_t max_iters;
  double dt;
  double young_modulus;
  double bend;
  double strain_limit; /* 0 = off; 0.05 = 5% */
  double air_drag;
  double stitch_stiffness;
  double contact_gap;
  double gravity[3];
  int32_t contact_self; /* 0 = STATIC only; 1 = STATIC + SHELL self */
} CpuContactParam;

typedef struct CpuContactReport {
  int32_t frames_advanced;
  int32_t frames_rejected;
  int32_t physics_implemented;
  int32_t intersection_count;
  double time;
  double max_strain; /* max(σ_max - 1, 0) over SHELL faces */
} CpuContactReport;

CPU_CONTACT_API const char *cpu_contact_version(void);
CPU_CONTACT_API void cpu_contact_version_components(
    int32_t *major, int32_t *minor, int32_t *patch);
CPU_CONTACT_API uint32_t cpu_contact_capabilities(void);

CPU_CONTACT_API void cpu_contact_set_threads(int32_t n);
CPU_CONTACT_API int32_t cpu_contact_get_threads(void);

CPU_CONTACT_API int cpu_contact_param_default(CpuContactParam *param);

CPU_CONTACT_API CpuContact *cpu_contact_create(void);
CPU_CONTACT_API void cpu_contact_destroy(CpuContact *solver);
CPU_CONTACT_API const char *cpu_contact_last_error(const CpuContact *solver);

/* Append a SHELL. faces index this call's verts, then become global. */
CPU_CONTACT_API int cpu_contact_add_shell(
    CpuContact *solver,
    const double *verts,
    int32_t n_verts,
    const int32_t *faces,
    int32_t n_faces);

/* Append a STATIC collider. Optional. */
CPU_CONTACT_API int cpu_contact_add_static(
    CpuContact *solver,
    const double *verts,
    int32_t n_verts,
    const int32_t *faces,
    int32_t n_faces);

/* 1:1 stitches into the concatenated SHELL vertex list. Replaces previous.
 * Rest length is 0 (coincidence). */
CPU_CONTACT_API int cpu_contact_set_stitches(
    CpuContact *solver, const int32_t *pairs, int32_t n_pairs);

/* Welded-seam springs. pairs: n*2 indices, rest_lengths: n.
 * Replaces previous edge springs. rest_length <= 0 uses the current length. */
CPU_CONTACT_API int cpu_contact_set_edge_springs(
    CpuContact *solver,
    const int32_t *pairs,
    const double *rest_lengths,
    int32_t n_springs);

/* Replace STATIC vertex positions. n_verts must match add_static. Faces stay. */
CPU_CONTACT_API int cpu_contact_update_static(
    CpuContact *solver, const double *verts, int32_t n_verts);

/* Optional per-face UV (3 corners * 2). n_faces must match the SHELL.
 * Used only to rotate the PPF rest frame (anisotropy axes). Metric rest
 * stays the 3D tangent edges, so F ≈ I at add_shell. */ 
CPU_CONTACT_API int cpu_contact_set_face_uv(
    CpuContact *solver, const double *uv, int32_t n_faces);

CPU_CONTACT_API int cpu_contact_set_param(
    CpuContact *solver, const CpuContactParam *param);
CPU_CONTACT_API int cpu_contact_get_param(
    const CpuContact *solver, CpuContactParam *param);

/* Advance up to n_frames. A frame that would increase intersections is
 * discarded (positions stay, frames_rejected increments). report may be NULL. */
CPU_CONTACT_API int cpu_contact_step(
    CpuContact *solver, int32_t n_frames, CpuContactReport *report);

CPU_CONTACT_API int cpu_contact_fetch(
    const CpuContact *solver, double *out_verts, int32_t n_verts);

CPU_CONTACT_API int32_t cpu_contact_intersection_count(const CpuContact *solver);
CPU_CONTACT_API double cpu_contact_max_strain(const CpuContact *solver);

CPU_CONTACT_API int32_t cpu_contact_n_verts(const CpuContact *solver);
CPU_CONTACT_API int32_t cpu_contact_n_faces(const CpuContact *solver);
CPU_CONTACT_API int32_t cpu_contact_n_static_verts(const CpuContact *solver);
CPU_CONTACT_API int32_t cpu_contact_n_static_faces(const CpuContact *solver);
CPU_CONTACT_API int32_t cpu_contact_n_stitches(const CpuContact *solver);
CPU_CONTACT_API int32_t cpu_contact_n_edge_springs(const CpuContact *solver);
CPU_CONTACT_API int32_t cpu_contact_frame(const CpuContact *solver);
CPU_CONTACT_API double cpu_contact_time(const CpuContact *solver);

#ifdef __cplusplus
}
#endif

#endif /* CPU_CONTACT_H */
