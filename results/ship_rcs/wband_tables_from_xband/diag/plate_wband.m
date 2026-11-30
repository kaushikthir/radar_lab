% Can MATLAB PO give W-band (76.5 GHz) RCS with X-band-sized meshes?
% Plates 0.5 m and 2 m vs the exact formula; edges are multiples of the
% X-band wavelength (3.19 cm = 8.1 W-band wavelengths).
here = fileparts(mfilename('fullpath'));
c = physconst('LightSpeed'); f = 76.5e9; lam = c/f; k = 2*pi/lam; lamX = c/9.41e9;
fprintf('W-band lambda %.4f m; X-band lambda %.4f m\n', lam, lamX);
for a = [0.5 2]
    P = [0 -a/2 -a/2; 0 a/2 -a/2; 0 a/2 a/2; 0 -a/2 a/2];
    fn = fullfile(here, sprintf('plate_%gm.stl', a)); stlwrite(triangulation([1 2 3; 1 3 4], P), fn);
    nulls = asind((1:4)*lam/a); az = 0:nulls(4)/800:nulls(4)*0.999;
    x = k*a*sind(az)/pi; sn = ones(size(x)); nz = x ~= 0; sn(nz) = sin(pi*x(nz))./(pi*x(nz));
    exact = 4*pi*a^4/lam^2 * cosd(az).^2 .* sn.^2;
    win = {az <= nulls(1)/2, az > nulls(1) & az < nulls(2), az > nulls(2) & az < nulls(3), az > nulls(3) & az < nulls(4)};
    for m = [1 2 3]
        edge = m*lamX; p = platform; p.FileName = fn; p.Units = 'm';
        msh = mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge/4);
        s = rcs(p, f, az, 0, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto"); s = s(:).';
        e = zeros(1, 4); for w = 1:4, e(w) = 10*log10(max(s(win{w}))) - 10*log10(max(exact(win{w}))); end
        fprintf('plate %.1f m, edge %d lamX (%.1f lamW): %5d tris, NaN %d, err peak %+.2f sl1 %+.2f sl2 %+.2f sl3 %+.2f dB (exact peak %.1f dBsm)\n', ...
            a, m, edge/lam, msh.NumTriangles, sum(isnan(s)), e, 10*log10(exact(1)));
    end
end
% A sphere (curved, needs facets to be fine geometrically): r 0.25 m vs rcssphere
r = 0.25; [X, Y, Z] = sphere(120); tri = surf2patch(X*r, Y*r, Z*r, 'triangles');
fs = fullfile(here, 'sphere.stl'); stlwrite(triangulation(tri.faces, tri.vertices), fs);
for m = [1 2 3]
    p = platform; p.FileName = fs; p.Units = 'm'; msh = mesh(p, MaxEdgeLength = m*lamX, MinEdgeLength = m*lamX/4);
    s = rcs(p, f, 0:10:350, 0, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto");
    ex = rcssphere(r, c, f);
    fprintf('sphere r 0.25 m, edge %d lamX: %6d tris, median err %+.2f dB, spread %.2f dB (exact %.2f dBsm)\n', ...
        m, msh.NumTriangles, 10*log10(median(s)) - 10*log10(ex(1)), 10*log10(max(s)/min(s)), 10*log10(ex(1)));
end
