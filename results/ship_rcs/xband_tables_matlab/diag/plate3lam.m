% Is MaxEdgeLength = 3*lambda (MinEdgeLength = edge/4) accurate enough for the
% big ships? Plates of 0.5 m and 2 m vs the exact formula, edges lambda..4 lambda.
here = fileparts(mfilename('fullpath'));
c = physconst('LightSpeed'); f = 9.41e9; lam = c/f; k = 2*pi/lam;
for a = [0.5 2]
    P = [0 -a/2 -a/2; 0 a/2 -a/2; 0 a/2 a/2; 0 -a/2 a/2];
    fn = fullfile(here, sprintf('plate_%gm.stl', a)); stlwrite(triangulation([1 2 3; 1 3 4], P), fn);
    nulls = asind((1:4)*lam/a); az = 0:nulls(4)/600:nulls(4)*0.999;
    x = k*a*sind(az)/pi; sn = ones(size(x)); nz = x ~= 0; sn(nz) = sin(pi*x(nz))./(pi*x(nz));
    exact = 4*pi*a^4/lam^2 * cosd(az).^2 .* sn.^2;
    win = {az <= nulls(1)/2, az > nulls(1) & az < nulls(2), az > nulls(2) & az < nulls(3), az > nulls(3) & az < nulls(4)};
    for fr = [1 2 3 4]
        edge = fr*lam; p = platform; p.FileName = fn; p.Units = 'm';
        m = mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge/4);
        s = rcs(p, f, az, 0, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto"); s = s(:).';
        e = zeros(1, 4); for w = 1:4, e(w) = 10*log10(max(s(win{w}))) - 10*log10(max(exact(win{w}))); end
        fprintf('plate %.1f m, edge %d lambda: %6d tris, NaN %d, err peak %+.2f sl1 %+.2f sl2 %+.2f sl3 %+.2f dB\n', a, fr, m.NumTriangles, sum(isnan(s)), e);
    end
end
