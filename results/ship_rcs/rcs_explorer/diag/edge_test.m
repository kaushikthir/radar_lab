% Does MATLAB rcs PO converge to pi r^2 as the solver triangles shrink?
% Smooth sphere r = 5 cm (r = 12.8 lambda at 76.5 GHz), input facets 2.6 mm (fine).
here = fileparts(mfilename('fullpath'));
c = physconst('LightSpeed'); f = 76.5e9; lam = c/f; r = 0.05; ex = 10*log10(pi*r^2);
[X, Y, Z] = sphere(120); tri = surf2patch(X*r, Y*r, Z*r, 'triangles');
fs = fullfile(here, 'sphere5cm.stl'); stlwrite(triangulation(tri.faces, tri.vertices), fs);
R = 10*2*(2*r)^2/lam;
for e = [2 1 0.5 0.25]
    p = platform; p.FileName = fs; p.Units = 'm';
    m = mesh(p, MaxEdgeLength = e*lam, MinEdgeLength = e*lam/4);
    t = tic; s = rcs(p, f, 0:15:345, 0, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto", Range = R);
    fprintf('edge %.2f lambda: %7d tris, median err %+6.2f dB, spread %5.2f dB, %.0f s\n', e, m.NumTriangles, ...
        10*log10(median(s)) - ex, 10*log10(max(s)/min(s)), toc(t));
end
