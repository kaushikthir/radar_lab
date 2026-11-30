"""Still pictures of canal scene v3 (from canal_scene_v3.html) with VTK, off screen:
the radar at the estimated capture spot and the HALO20 beam (-3 dB, 4.9 x 25 deg)."""
import json, base64, sys, numpy as np, vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
s = open("../../assets/worlds/canal_v3/source/canal_scene_v3.html").read(); i = s.index("const D=") + 8
D = json.loads(s[i:s.index(";\n", i)])
RX, RY, RZ = 25.13, -203.08, D["radar"]
ren = vtk.vtkRenderer(); ren.SetBackground(0.73, 0.83, 0.91); ren.SetBackground2(0.93, 0.95, 0.97); ren.GradientBackgroundOn()
def add_tris(t, colour, opacity=1.0, lighting=True):
    t = np.asarray(t, np.float32).reshape(-1, 3); n = len(t) // 3
    pts = vtk.vtkPoints(); pts.SetData(numpy_to_vtk(t, deep=True))
    cells = np.hstack([np.full((n, 1), 3), np.arange(3 * n).reshape(n, 3)]).astype(np.int64).ravel()
    ca = vtk.vtkCellArray(); ca.SetCells(n, numpy_to_vtkIdTypeArray(cells, deep=True))
    pd = vtk.vtkPolyData(); pd.SetPoints(pts); pd.SetPolys(ca)
    m = vtk.vtkPolyDataMapper(); m.SetInputData(pd)
    a = vtk.vtkActor(); a.SetMapper(m); p = a.GetProperty()
    p.SetColor(*[int(colour[k:k + 2], 16) / 255 for k in (1, 3, 5)]); p.SetOpacity(opacity)
    p.SetInterpolationToFlat(); p.SetAmbient(0.35); p.SetDiffuse(0.75); p.SetBackfaceCulling(False)
    if not lighting: p.LightingOff()
    ren.AddActor(a); return a
for name, b64, col in D["groups"]:
    t = np.frombuffer(base64.b64decode(b64), np.float32).reshape(-1, 3, 3)
    add_tris(t, col if col.startswith("#") and len(col) == 7 else "#999999")
W = 3000; add_tris([[(-W, -W, -0.05), (W, -W, -0.05), (W, W, -0.05)], [(-W, -W, -0.05), (W, W, -0.05), (-W, W, -0.05)]], "#2f5d6e")
# radar mast + antenna
def cyl(x, y, z0, z1, r, n=12):
    a = np.linspace(0, 2 * np.pi, n + 1); out = []
    for a0, a1 in zip(a[:-1], a[1:]):
        p0, p1 = (x + r * np.cos(a0), y + r * np.sin(a0)), (x + r * np.cos(a1), y + r * np.sin(a1))
        out += [[(*p0, z0), (*p1, z0), (*p1, z1)], [(*p0, z0), (*p1, z1), (*p0, z1)]]
    return out
add_tris(cyl(RX, RY, 0, RZ, 0.35), "#e02020"); add_tris(cyl(RX, RY, RZ - 0.4, RZ + 0.4, 1.0), "#ff3030")
# HALO20 beam wedge toward bearing AZ
AZ = float(sys.argv[1]) if len(sys.argv) > 1 else 75.0
def beam(h, v, R, az):
    def d(a, e): b = np.radians(az) + a; return (RX + R * np.sin(b) * np.cos(e), RY + R * np.cos(b) * np.cos(e), RZ + R * np.sin(e))
    hh, vv = np.radians(h / 2), np.radians(v / 2); c = [d(-hh, -vv), d(hh, -vv), d(hh, vv), d(-hh, vv)]; o = (RX, RY, RZ)
    return [[o, c[k], c[(k + 1) % 4]] for k in range(4)] + [[c[0], c[1], c[2]], [c[0], c[2], c[3]]]
add_tris(beam(4.9, 25, 330, AZ), "#ffb000", opacity=0.28, lighting=False)
rw = vtk.vtkRenderWindow(); rw.SetOffScreenRendering(1); rw.AddRenderer(ren); rw.SetSize(1800, 1000); rw.SetMultiSamples(8)
light = vtk.vtkLight(); light.SetLightTypeToSceneLight(); light.SetPosition(-800, -1500, 1600); light.SetFocalPoint(150, -300, 0); light.SetIntensity(0.9); ren.AddLight(light)
views = {"oblique": ((-260, -620, 210), (150, -260, 0)), "radar_view": ((RX - 20, RY - 40, 22), (RX + 150, RY + 30, 4))}
for vname, (pos, foc) in views.items():
    cam = ren.GetActiveCamera(); cam.SetPosition(*pos); cam.SetFocalPoint(*foc); cam.SetViewUp(0, 0, 1); cam.SetViewAngle(45 if vname == "oblique" else 70)
    ren.ResetCameraClippingRange(); rw.Render()
    w2i = vtk.vtkWindowToImageFilter(); w2i.SetInput(rw); w2i.ReadFrontBufferOff(); w2i.Update()
    wr = vtk.vtkPNGWriter(); wr.SetFileName(f"scene_v3_{vname}.png"); wr.SetInputConnection(w2i.GetOutputPort()); wr.Write()
    print("wrote", vname)
