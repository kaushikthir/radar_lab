% With Range in the far field: (1) is 10x the far-field distance enough (2 m plate, W-band)?
% (2) does the faceted-sphere error at W-band come from facet size? Sphere r = 0.25 m tessellated
% at different resolutions (input facets), remeshed so MATLAB's mesh follows the input facets.
here = fileparts(mfilename('fullpath'));
c = physconst('LightSpeed'); f = 76.5e9; lam = c/f;
a = 2; fn = fullfile(here, 'plate_2m.stl');
p = platform; p.FileName = fn; p.Units = 'm'; mesh(p, MaxEdgeLength = a/40, MinEdgeLength = a/160);
ff = 2*(a*sqrt(2))^2/lam;
s = rcs(p, f, 0, 0, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto", Range = 10*ff);
fprintf('2 m plate, W-band, Range = 10x far field: peak err %+.2f dB\n', 10*log10(s) - 10*log10(4*pi*a^4/lam^2));
r = 0.25; ex = 10*log10(pi*r^2);
for n = [60 120 240 480]
    [X, Y, Z] = sphere(n); tri = surf2patch(X*r, Y*r, Z*r, 'triangles');
    fs = fullfile(here, sprintf('sphere_%d.stl', n)); stlwrite(triangulation(tri.faces, tri.vertices), fs);
    facet = 2*pi*r/n;                                   % facet size along the equator
    p = platform; p.FileName = fs; p.Units = 'm';
    m = mesh(p, MaxEdgeLength = facet, MinEdgeLength = facet/4);
    ffs = 2*(2*r)^2/lam;
    s = rcs(p, f, 0:7.5:352.5, 0, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto", Range = 10*ffs);
    fresnel = sqrt(lam*r);
    fprintf('sphere r 0.25 m, %3d facets round (facet %.1f mm = %.2f Fresnel zone): %7d tris, median err %+6.2f dB, spread %5.2f dB\n', ...
        n, facet*1e3, facet/fresnel, m.NumTriangles, 10*log10(median(s)) - ex, 10*log10(max(s)/min(s)));
end
