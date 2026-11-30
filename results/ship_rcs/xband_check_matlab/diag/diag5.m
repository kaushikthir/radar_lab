% Why is UseFileAsMesh=true 3 dB low on the plate?
d = fileparts(mfilename('fullpath')); up = fileparts(d);
f = 9.41e9; lam = physconst('LightSpeed')/f; a = 0.5; ex = 10*log10(4*pi*a^4/lam^2);
P = [0 -a/2 -a/2; 0 a/2 -a/2; 0 a/2 a/2; 0 -a/2 a/2];
stlwrite(triangulation([1 2 3; 1 3 4], P), fullfile(d,'plate_fwd.stl'));   % normal +x
stlwrite(triangulation([1 3 2; 1 4 3], P), fullfile(d,'plate_rev.stl'));   % normal -x
% plate split into a regular grid of 32x32 squares, shared vertices
[Y,Z] = meshgrid(linspace(-a/2,a/2,33)); V = [zeros(numel(Y),1) Y(:) Z(:)];
DT = delaunay(Y(:), Z(:)); stlwrite(triangulation(DT, V), fullfile(d,'plate_grid.stl'));
cases = {'plate_fwd', 'plate_rev', 'plate_grid'};
for i = 1:3
    fn = fullfile(d, [cases{i} '.stl']);
    p = platform(FileName=fn, Units='m', UseFileAsMesh=true);
    s1 = rcs(p, f, 0, 0, Solver="PO", Polarization="HH", Scale="linear");
    s2 = rcs(p, f, 180, 0, Solver="PO", Polarization="HH", Scale="linear");
    q = platform(FileName=fn, Units='m'); m = mesh(q, MaxEdgeLength=lam);
    s3 = rcs(q, f, 0, 0, Solver="PO", Polarization="HH", Scale="linear");
    fprintf('%-11s fixed mesh: az0 %+.2f dB, az180 %+.2f dB | remeshed (%d tris): az0 %+.2f dB  (vs exact)\n', ...
        cases{i}, 10*log10(s1)-ex, 10*log10(s2)-ex, m.NumTriangles, 10*log10(s3)-ex);
end
