% Does rcs() evaluate the field at a finite distance (Range) that is inside the
% far field for large objects? Plates against the exact formula, default Range vs huge Range.
here = fileparts(mfilename('fullpath'));
c = physconst('LightSpeed');
cases = [76.5e9 0.5; 76.5e9 2; 9.41e9 2; 9.41e9 8];   % frequency, plate size
for i = 1:size(cases, 1)
    f = cases(i, 1); a = cases(i, 2); lam = c/f; k = 2*pi/lam;
    P = [0 -a/2 -a/2; 0 a/2 -a/2; 0 a/2 a/2; 0 -a/2 a/2];
    fn = fullfile(here, sprintf('plate_%gm.stl', a)); stlwrite(triangulation([1 2 3; 1 3 4], P), fn);
    exact = 10*log10(4*pi*a^4/lam^2);
    edge = max(lam, a/40);                      % keep triangle counts modest
    p = platform; p.FileName = fn; p.Units = 'm'; m = mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge/4);
    try, R0 = getRadiationSphereRadius(p, f); catch, R0 = NaN; end
    ff = 2*(a*sqrt(2))^2/lam;                   % far-field distance (diagonal)
    s_def = rcs(p, f, 0, 0, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto");
    s_far = rcs(p, f, 0, 0, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto", Range = 1000*ff);
    fprintf('f %5.2f GHz plate %.1f m (%d tris): default Range %.4g m, far field %.4g m | peak err default %+6.2f dB, Range=1000x far field %+6.2f dB\n', ...
        f/1e9, a, m.NumTriangles, R0, ff, 10*log10(s_def) - exact, 10*log10(s_far) - exact);
end
