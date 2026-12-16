"""
FULL MBB BEAM IN BLENDER
Builds a printable 3D model of the optimized MBB beam from the density file
written by mbb_full_beam.m (mbb_full_density.csv).

Use: Blender > Scripting workspace > Open this file > set CSV_PATH > Run Script.
Or from a terminal:  blender --background --python mbb_full_beam_blender.py
Tested with Blender 4.x / 5.x (uses only bpy, bmesh and numpy bundled with Blender).
"""
import os
import bpy, bmesh
import numpy as np

# ---------------- PARAMETERS ----------------
CSV_PATH   = os.path.join(os.path.dirname(bpy.data.filepath) or os.getcwd(), "mbb_full_density.csv")
STL_PATH   = os.path.join(os.path.dirname(CSV_PATH), "MBB_beam_full_blender.stl")
L_FULL     = 180.0   # length of the full beam [mm]
THICKNESS  = 10.0    # extrusion thickness [mm]
THRESHOLD  = 0.5     # density threshold solid/void
UPSAMPLE   = 4       # bilinear upsampling of the density (smoother edges)
VOXEL_SIZE = 0.3     # remesh voxel size [mm]: makes the mesh watertight
SMOOTH     = True    # light smoothing of the staircase edges
DECIMATE   = 0.3     # keep this fraction of faces (1.0 = no reduction)

# ---------------- 1. READ THE DENSITY ----------------
rho = np.loadtxt(CSV_PATH, delimiter=",")
ny, nx = rho.shape                       # row 0 = top of the beam
h = L_FULL / nx                          # element size [mm]
print(f"Density {nx} x {ny} elements, element size {h:.3f} mm")

def upsample(a, f):
    """Bilinear interpolation of element-centre values onto an f-times finer grid."""
    r, c = a.shape
    yi = (np.arange(r * f) + 0.5) / f - 0.5
    xi = (np.arange(c * f) + 0.5) / f - 0.5
    yi = np.clip(yi, 0, r - 1); xi = np.clip(xi, 0, c - 1)
    y0 = np.floor(yi).astype(int); x0 = np.floor(xi).astype(int)
    y1 = np.minimum(y0 + 1, r - 1); x1 = np.minimum(x0 + 1, c - 1)
    wy = (yi - y0)[:, None]; wx = (xi - x0)[None, :]
    return ((1 - wy) * (1 - wx) * a[np.ix_(y0, x0)] + (1 - wy) * wx * a[np.ix_(y0, x1)]
            + wy * (1 - wx) * a[np.ix_(y1, x0)] + wy * wx * a[np.ix_(y1, x1)])

solid = upsample(rho, UPSAMPLE) >= THRESHOLD
d = h / UPSAMPLE                          # cell size [mm]
R, C = solid.shape
print(f"Solid fraction after threshold: {solid.mean():.3f}")

# ---------------- 2. SCENE AND UNITS (1 Blender unit = 1 mm) ----------------
bpy.ops.object.select_all(action="SELECT")
bpy.ops.object.delete()
us = bpy.context.scene.unit_settings
us.system = "METRIC"; us.scale_length = 0.001; us.length_unit = "MILLIMETERS"

# ---------------- 3. FLAT MESH OF THE SOLID CELLS ----------------
bm = bmesh.new()
vid = {}
def vert(i, j):                           # grid node (row i, column j)
    if (i, j) not in vid:
        vid[(i, j)] = bm.verts.new((j * d, (R - i) * d, 0.0))
    return vid[(i, j)]
for i, j in zip(*np.nonzero(solid)):
    bm.faces.new((vert(i + 1, j), vert(i + 1, j + 1), vert(i, j + 1), vert(i, j)))

# ---------------- 4. EXTRUDE THROUGH THE THICKNESS ----------------
ext = bmesh.ops.extrude_face_region(bm, geom=bm.faces[:])
top_verts = [g for g in ext["geom"] if isinstance(g, bmesh.types.BMVert)]
bmesh.ops.translate(bm, verts=top_verts, vec=(0.0, 0.0, THICKNESS))
bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])

mesh = bpy.data.meshes.new("MBB_beam_full")
bm.to_mesh(mesh); bm.free()
obj = bpy.data.objects.new("MBB_beam_full", mesh)
bpy.context.collection.objects.link(obj)
bpy.context.view_layer.objects.active = obj
obj.select_set(True)

# ---------------- 5. REMESH (WATERTIGHT) AND SMOOTH ----------------
rem = obj.modifiers.new("Remesh", "REMESH")
rem.mode = "VOXEL"; rem.voxel_size = VOXEL_SIZE; rem.adaptivity = 0.0
bpy.ops.object.modifier_apply(modifier=rem.name)
if SMOOTH:
    sm = obj.modifiers.new("Smooth", "CORRECTIVE_SMOOTH")
    sm.iterations = 5; sm.use_only_smooth = True
    bpy.ops.object.modifier_apply(modifier=sm.name)

if DECIMATE < 1.0:
    dec = obj.modifiers.new("Decimate", "DECIMATE")
    dec.ratio = DECIMATE
    bpy.ops.object.modifier_apply(modifier=dec.name)

# material for the viewport
mat = bpy.data.materials.new("PLA_blue")
mat.diffuse_color = (0.15, 0.45, 0.90, 1.0)
obj.data.materials.append(mat)

# ---------------- 6. CHECK AND EXPORT ----------------
bm = bmesh.new(); bm.from_mesh(obj.data)
non_manifold = sum(1 for e in bm.edges if not e.is_manifold)
volume = bm.calc_volume(signed=False)
bm.free()
dims = obj.dimensions
print(f"Model: {dims.x:.1f} x {dims.y:.1f} x {dims.z:.1f} mm, volume {volume/1000:.1f} cm^3, "
      f"{len(obj.data.polygons)} faces, non-manifold edges: {non_manifold}")

if hasattr(bpy.ops.wm, "stl_export"):          # Blender 4.2 and later
    bpy.ops.wm.stl_export(filepath=STL_PATH, export_selected_objects=True, global_scale=1.0)
else:                                           # older versions
    bpy.ops.export_mesh.stl(filepath=STL_PATH, use_selection=True, global_scale=1.0)
print("Written:", STL_PATH)
