# SPDX-License-Identifier: Apache-2.0
"""Drape a sheet onto a sphere with cpu-contact-solver and keyframe it.

Blender is Z-up. Gravity is (0, 0, -9.8). No pins.
"""

from __future__ import annotations

import ctypes
import math
import sys
from pathlib import Path

import bpy
from mathutils import Vector

ROOT = Path(r"C:\Users\azoo\git\cpu-contact-solver")
if str(ROOT / "python") not in sys.path:
    sys.path.insert(0, str(ROOT / "python"))

import cpu_contact as ccs  # noqa: E402

SCENE_NAME = "CpuContactDemo"
CLOTH_NAME = "CCS_Cloth"
BODY_NAME = "CCS_Body"
FRAMES = 56
GRID = 12
CLOTH_SIZE = 0.50
CLOTH_Z = 0.38
SPHERE_R = 0.15


def _grid(n: int, size: float, z: float):
    verts = []
    faces = []
    step = size / (n - 1)
    origin = -0.5 * size
    for j in range(n):
        for i in range(n):
            verts.append((origin + i * step, origin + j * step, z))
    for j in range(n - 1):
        for i in range(n - 1):
            a = j * n + i
            faces.append((a, a + 1, a + n + 1))
            faces.append((a, a + n + 1, a + n))
    return verts, faces


def _icosphere(radius: float, subdiv: int = 2):
    t = (1.0 + math.sqrt(5.0)) / 2.0
    raw = [
        (-1, t, 0),
        (1, t, 0),
        (-1, -t, 0),
        (1, -t, 0),
        (0, -1, t),
        (0, 1, t),
        (0, -1, -t),
        (0, 1, -t),
        (t, 0, -1),
        (t, 0, 1),
        (-t, 0, -1),
        (-t, 0, 1),
    ]

    def norm(p):
        l = math.sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) or 1.0
        return (p[0] / l, p[1] / l, p[2] / l)

    verts = [norm(p) for p in raw]
    faces = [
        (0, 11, 5),
        (0, 5, 1),
        (0, 1, 7),
        (0, 7, 10),
        (0, 10, 11),
        (1, 5, 9),
        (5, 11, 4),
        (11, 10, 2),
        (10, 7, 6),
        (7, 1, 8),
        (3, 9, 4),
        (3, 4, 2),
        (3, 2, 6),
        (3, 6, 8),
        (3, 8, 9),
        (4, 9, 5),
        (2, 4, 11),
        (6, 2, 10),
        (8, 6, 7),
        (9, 8, 1),
    ]
    mid = {}

    def midpoint(a, b):
        key = (a, b) if a < b else (b, a)
        if key in mid:
            return mid[key]
        pa, pb = verts[a], verts[b]
        idx = len(verts)
        verts.append(norm(((pa[0] + pb[0]) * 0.5, (pa[1] + pb[1]) * 0.5, (pa[2] + pb[2]) * 0.5)))
        mid[key] = idx
        return idx

    for _ in range(subdiv):
        nxt = []
        mid.clear()
        for a, b, c in faces:
            ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            nxt.extend(((a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)))
        faces = nxt
    verts = [(p[0] * radius, p[1] * radius, p[2] * radius) for p in verts]
    return verts, faces


def _mesh_object(name, verts, faces, collection):
    old = bpy.data.objects.get(name)
    if old is not None:
        bpy.data.objects.remove(old, do_unlink=True)
    mesh = bpy.data.meshes.get(name)
    if mesh is not None:
        bpy.data.meshes.remove(mesh)
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(verts, [], faces)
    mesh.update()
    obj = bpy.data.objects.new(name, mesh)
    collection.objects.link(obj)
    return obj


def _material(name, color, roughness=0.45):
    mat = bpy.data.materials.get(name)
    if mat is None:
        mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get("Principled BSDF")
    if bsdf is not None:
        bsdf.inputs["Base Color"].default_value = (*color, 1.0)
        bsdf.inputs["Roughness"].default_value = roughness
    return mat


def _ensure_scene():
    scene = bpy.data.scenes.get(SCENE_NAME)
    if scene is None:
        scene = bpy.data.scenes.new(SCENE_NAME)
    bpy.context.window.scene = scene
    scene.collection
    return scene


def _look_at(obj, target, loc):
    obj.location = loc
    direction = Vector(target) - Vector(loc)
    obj.rotation_euler = direction.to_track_quat("-Z", "Y").to_euler()


def run():
    dll_path = ROOT / "build" / "cpu_contact_drape4.dll"
    if not dll_path.is_file():
        dll_path = ROOT / "build" / "cpu_contact.dll"
    lib = ccs.load(dll_path)
    cloth_v, cloth_f = _grid(GRID, CLOTH_SIZE, CLOTH_Z)
    body_v, body_f = _icosphere(SPHERE_R, subdiv=2)

    solver = lib.cpu_contact_create()
    if not solver:
        raise RuntimeError("cpu_contact_create failed")

    report = {}
    try:
        cv = (ctypes.c_double * (len(cloth_v) * 3))(
            *[c for p in cloth_v for c in p]
        )
        cf = (ctypes.c_int32 * (len(cloth_f) * 3))(
            *[i for f in cloth_f for i in f]
        )
        bv = (ctypes.c_double * (len(body_v) * 3))(
            *[c for p in body_v for c in p]
        )
        bf = (ctypes.c_int32 * (len(body_f) * 3))(
            *[i for f in body_f for i in f]
        )
        rc = lib.cpu_contact_add_shell(solver, cv, len(cloth_v), cf, len(cloth_f))
        if rc != ccs.CPU_CONTACT_OK:
            raise RuntimeError(f"add_shell {rc} {lib.cpu_contact_last_error(solver)}")
        rc = lib.cpu_contact_add_static(solver, bv, len(body_v), bf, len(body_f))
        if rc != ccs.CPU_CONTACT_OK:
            raise RuntimeError(f"add_static {rc} {lib.cpu_contact_last_error(solver)}")

        param = ccs.CpuContactParam()
        lib.cpu_contact_param_default(ctypes.byref(param))
        param.gravity[0] = 0.0
        param.gravity[1] = 0.0
        param.gravity[2] = -9.8
        param.dt = 0.010
        param.max_iters = 18
        param.young_modulus = 8.0
        param.bend = 0.25
        param.strain_limit = 0.08
        param.air_drag = 0.6
        param.contact_gap = 0.006
        lib.cpu_contact_set_param(solver, ctypes.byref(param))

        cached = [list(cloth_v)]
        step_rep = ccs.CpuContactReport()
        out = (ctypes.c_double * (len(cloth_v) * 3))()
        for _ in range(FRAMES):
            rc = lib.cpu_contact_step(solver, 1, ctypes.byref(step_rep))
            if rc != ccs.CPU_CONTACT_OK:
                raise RuntimeError(
                    f"step {rc} {lib.cpu_contact_last_error(solver)}"
                )
            lib.cpu_contact_fetch(solver, out, len(cloth_v))
            frame = [
                (out[3 * i], out[3 * i + 1], out[3 * i + 2])
                for i in range(len(cloth_v))
            ]
            cached.append(frame)

        report = {
            "frames_written": len(cached),
            "last_advanced": int(step_rep.frames_advanced),
            "last_rejected": int(step_rep.frames_rejected),
            "intersection_count": int(step_rep.intersection_count),
            "max_strain": float(step_rep.max_strain),
            "n_verts": len(cloth_v),
            "n_faces": len(cloth_f),
            "n_body_verts": len(body_v),
            "version": lib.cpu_contact_version().decode("ascii"),
            "dll": str(dll_path.name),
        }
    finally:
        lib.cpu_contact_destroy(solver)

    scene = _ensure_scene()
    col = scene.collection
    cloth = _mesh_object(CLOTH_NAME, cached[0], cloth_f, col)
    body = _mesh_object(BODY_NAME, body_v, body_f, col)
    cloth.data.materials.clear()
    cloth.data.materials.append(_material("CCS_ClothMat", (0.82, 0.22, 0.28)))
    body.data.materials.clear()
    body.data.materials.append(_material("CCS_BodyMat", (0.18, 0.20, 0.24), 0.35))

    cloth.shape_key_add(name="Basis")
    keys = []
    for i, pts in enumerate(cached[1:], start=1):
        sk = cloth.shape_key_add(name=f"F{i:03d}")
        for vi, p in enumerate(pts):
            sk.data[vi].co = p
        keys.append(sk)

    scene.frame_start = 1
    scene.frame_end = len(cached)
    scene.frame_current = len(cached)
    for i, sk in enumerate(keys, start=2):
        sk.value = 0.0
        sk.keyframe_insert("value", frame=1)
        sk.keyframe_insert("value", frame=i - 1)
        sk.value = 1.0
        sk.keyframe_insert("value", frame=i)
        if i < len(cached):
            sk.value = 0.0
            sk.keyframe_insert("value", frame=i + 1)

    cam = bpy.data.objects.get("CCS_Camera")
    if cam is None:
        cam_data = bpy.data.cameras.new("CCS_Camera")
        cam = bpy.data.objects.new("CCS_Camera", cam_data)
        col.objects.link(cam)
    cam.data.lens = 50
    _look_at(cam, (0.0, 0.0, 0.05), (0.85, -0.95, 0.55))
    scene.camera = cam

    light = bpy.data.objects.get("CCS_Light")
    if light is None:
        light_data = bpy.data.lights.new("CCS_Light", "AREA")
        light = bpy.data.objects.new("CCS_Light", light_data)
        col.objects.link(light)
    light.data.energy = 250
    light.data.size = 1.2
    light.location = (0.6, -0.4, 1.1)

    world = scene.world
    if world is None:
        world = bpy.data.worlds.new("CCS_World")
        scene.world = world
    world.use_nodes = True
    bg = world.node_tree.nodes.get("Background")
    if bg is not None:
        bg.inputs[0].default_value = (0.03, 0.03, 0.035, 1.0)
        bg.inputs[1].default_value = 0.4

    for area in bpy.context.screen.areas:
        if area.type != "VIEW_3D":
            continue
        space = area.spaces.active
        space.shading.type = "MATERIAL"
        space.region_3d.view_perspective = "PERSP"
        space.region_3d.view_location = (0.0, 0.0, 0.08)
        space.region_3d.view_distance = 1.35
        space.region_3d.view_rotation = (0.72, 0.22, 0.28, 0.59)
        break

    out_blend = ROOT / "demos" / "drape_demo.blend"
    out_blend.parent.mkdir(parents=True, exist_ok=True)
    bpy.ops.wm.save_as_mainfile(filepath=str(out_blend), copy=True)
    report["blend"] = str(out_blend)
    report["scene"] = SCENE_NAME
    return report


if __name__ == "__main__":
    print(run())
