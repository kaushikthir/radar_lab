% Rough mesh: MATLAB remesher at coarse MaxEdgeLength (+ MinEdgeLength to avoid
% the mm-triangle NaN). Plate error, then commando NaN check and timing.
d = fileparts(mfilename('fullpath')); up = fileparts(d);
f = 9.41e9; lam = physconst('LightSpeed')/f; a = 0.5;
az = 0:0.05:30; x = 2*pi/lam*a*sind(az)/pi; sn = ones(size(x)); nz = x~=0; sn(nz) = sin(pi*x(nz))./(pi*x(nz));
exact = 4*pi*a^4/lam^2*cosd(az).^2.*sn.^2; nulls = asind((1:2)*lam/a);
w1 = az > nulls(1) & az < nulls(2);
for m = [2 4 8]
    p = platform(FileName=fullfile(up,'plate_0p5m.stl'), Units='m');
    me = mesh(p, MaxEdgeLength=m*lam, MinEdgeLength=m*lam/4);
    s = rcs(p, f, az, 0, Solver="PO", Polarization="HH", Scale="linear");
    fprintf('plate remesh max %d lambda: %5d tris, peak %+.2f dB, sl1 %+.2f dB\n', m, me.NumTriangles, ...
        10*log10(s(1)/exact(1)), 10*log10(max(s(w1))/max(exact(w1))));
end
for m = [1 2 4]
    p = platform(FileName=fullfile(up,'ship1_commando_8m.stl'), Units='m');
    try
        me = mesh(p, MaxEdgeLength=m*lam, MinEdgeLength=m*lam/4);
        tic; s = rcs(p, f, 0:10:350, 0.5, Solver="PO", Polarization="HH", Scale="linear", UseGPU="auto"); t = toc;
        fprintf('commando remesh max %d lambda: %7d tris, 36 angles %.1f s, NaN %d, median %.2f dBsm\n', ...
            m, me.NumTriangles, t, nnz(isnan(s)), 10*log10(median(s)));
    catch e, fprintf('commando max %d lambda: %s\n', m, e.message); end
end
