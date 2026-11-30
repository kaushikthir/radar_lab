"""Wiki stills of canal scene v3 as it is now (assets/worlds/canal_v3, jungle_forest), VTK off screen.

  scene_v3_3d.jpg       oblique view, heights x3, HALO20 beam (-3 dB, 4.9 x 25 deg, 500 m) from the radar
  scene_v3_topdown.jpg  view from above, radar spot marked

    python3 results/canal/render_scene_v3_wiki.py [scene] [bearing_deg]     (default canal_v3_capture 75)
"""
import os, struct, sys
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(LAB, "tools"))
import scenes  # noqa: E402

SCENE = sys.argv[1] if len(sys.argv) > 1 else "canal_v3_capture"
AZ = float(sys.argv[2]) if len(sys.argv) > 2 else 75.0
sc = scenes.load(SCENE)
RX, RY, RZ = sc["radar"]["east"], sc["radar"]["north"], sc["radar"]["height_m"]
COL = {"land_west": "#5d6b48", "land_coney": "#4f5e3c", "west_wall": "#9a9a9a", "parapet": "#8a8a80", "railing": "#c8ccd0",
       "promenade": "#6d6a60", "cycle_path": "#3a3a3e", "path_red_lines": "#d8343a", "path_dashes": "#f2f2f2",
       "path_lamps": "#1f1f22", "lamp_heads": "#fff1b0", "benches": "#8a5a32", "east_wall": "#9a9a9a", "platform": "#a050c0",
       "dam": "#9c9a92", "dam_road": "#55575a", "dam_fence": "#3c7a4a", "lamp_posts": "#2b2b2b", "rain_trees": "#4f8a3a",
       "understory": "#7ab04a", "jungle_forest": "#2f5f30", "overhangs": "#5a9a4a", "floats": "#ff9a30",
       "sit_buildings": "#c8a27a", "bridge": "#d0d0d0"}


def read_stl(p):
    b = open(p, "rb").read()
    n = struct.unpack("<I", b[80:84])[0]
    return np.frombuffer(b[84:84 + 50 * n], np.dtype([("n", "<3f4"), ("v", "<9f4"), ("a", "<u2")]))["v"].reshape(-1, 3).copy()


def actor(t, colour, opacity=1.0, lighting=True):
    t = np.asarray(t, np.float32).reshape(-1, 3)
    n = len(t) // 3
    pts = vtk.vtkPoints()
    pts.SetData(numpy_to_vtk(t, deep=True))
    cells = np.hstack([np.full((n, 1), 3), np.arange(3 * n).reshape(n, 3)]).astype(np.int64).ravel()
    ca = vtk.vtkCellArray()
    ca.SetCells(n, numpy_to_vtkIdTypeArray(cells, deep=True))
    pd = vtk.vtkPolyData()
    pd.SetPoints(pts)
    pd.SetPolys(ca)
    m = vtk.vtkPolyDataMapper()
    m.SetInputData(pd)
    a = vtk.vtkActor()
    a.SetMapper(m)
    p = a.GetProperty()
    p.SetColor(*[int(colour[k:k + 2], 16) / 255 for k in (1, 3, 5)])
    p.SetOpacity(opacity)
    p.SetInterpolationToFlat()
    p.SetAmbient(0.35)
    p.SetDiffuse(0.75)
    if not lighting:
        p.LightingOff()
    return a


def cyl(x, y, z0, z1, r, n=12):
    a = np.linspace(0, 2 * np.pi, n + 1)
    out = []
    for a0, a1 in zip(a[:-1], a[1:]):
        p0, p1 = (x + r * np.cos(a0), y + r * np.sin(a0)), (x + r * np.cos(a1), y + r * np.sin(a1))
        out += [[(*p0, z0), (*p1, z0), (*p1, z1)], [(*p0, z0), (*p1, z1), (*p0, z1)]]
    return out


def beam(h, v, R, az, zs):
    def d(a, e):
        b = np.radians(az) + a
        return (RX + R * np.sin(b) * np.cos(e), RY + R * np.cos(b) * np.cos(e), (RZ + R * np.sin(e)) * zs)
    hh, vv = np.radians(h / 2), np.radians(v / 2)
    c = [d(-hh, -vv), d(hh, -vv), d(hh, vv), d(-hh, vv)]
    o = (RX, RY, RZ * zs)
    return [[o, c[k], c[(k + 1) % 4]] for k in range(4)] + [[c[0], c[1], c[2]], [c[0], c[2], c[3]]]


def render(zs, cam_fn, out, size, beam_on, mark):
    ren = vtk.vtkRenderer()
    ren.SetBackground(0.73, 0.83, 0.91)
    ren.SetBackground2(0.93, 0.95, 0.97)
    ren.GradientBackgroundOn()
    for name, path in scenes.world_parts(sc["world"]):
        v = read_stl(path)
        v[:, 2] *= zs
        ren.AddActor(actor(v, COL.get(name, "#999999")))
    W = 3000
    ren.AddActor(actor([[(-W, -W, -0.05), (W, -W, -0.05), (W, W, -0.05)], [(-W, -W, -0.05), (W, W, -0.05), (-W, W, -0.05)]], "#2f5d6e"))
    for r in range(100, 901, 100):                                  # range rings from the radar
        a = np.linspace(0, 2 * np.pi, 361)
        ring = []
        for a0, a1 in zip(a[:-1], a[1:]):
            p = [(RX + rr * np.sin(t), RY + rr * np.cos(t), 0.05) for rr in (r - 0.8, r + 0.8) for t in (a0, a1)]
            ring += [[p[0], p[1], p[3]], [p[0], p[3], p[2]]]
        ren.AddActor(actor(ring, "#ffffff", 0.45, False))
    ren.AddActor(actor(cyl(RX, RY, 0, RZ * zs, 0.35 * mark), "#e02020"))
    ren.AddActor(actor(cyl(RX, RY, RZ * zs - 0.4 * mark, RZ * zs + 0.4 * mark, 1.2 * mark), "#ff3030"))
    if beam_on:
        ren.AddActor(actor(beam(4.9, 25, 500, AZ, zs), "#ffb000", 0.25, False))
    rw = vtk.vtkRenderWindow()
    rw.SetOffScreenRendering(1)
    rw.AddRenderer(ren)
    rw.SetSize(*size)
    rw.SetMultiSamples(8)
    light = vtk.vtkLight()
    light.SetLightTypeToSceneLight()
    light.SetPosition(-800, -1500, 1600)
    light.SetFocalPoint(150, -300, 0)
    light.SetIntensity(0.9)
    ren.AddLight(light)
    cam_fn(ren.GetActiveCamera())
    ren.ResetCameraClippingRange()
    rw.Render()
    w2i = vtk.vtkWindowToImageFilter()
    w2i.SetInput(rw)
    w2i.ReadFrontBufferOff()
    w2i.Update()
    wr = vtk.vtkPNGWriter()
    wr.SetFileName(out)
    wr.SetInputConnection(w2i.GetOutputPort())
    wr.Write()
    from PIL import Image
    Image.open(out).convert("RGB").save(out.replace(".png", ".jpg"), quality=88)
    os.remove(out)
    print("wrote", out.replace(".png", ".jpg"))


def oblique(c):
    c.SetPosition(-150, -760, 620)          # from the south-west, above the campus
    c.SetFocalPoint(RX + 80, RY - 50, 0)
    c.SetViewUp(0, 0, 1)
    c.SetViewAngle(50)


def topdown(c):
    c.SetPosition(150, -330, 2500)
    c.SetFocalPoint(150, -330, 0)
    c.SetViewUp(0, 1, 0)
    c.ParallelProjectionOn()
    c.SetParallelScale(520)


render(3.0, oblique, os.path.join(HERE, "scene_v3_3d.png"), (1800, 1100), True, 1.0)
render(1.0, topdown, os.path.join(HERE, "scene_v3_topdown.png"), (1300, 1300), False, 9.0)
