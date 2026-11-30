% FREMM gave NaN at every angle with MaxEdge 3 lambda, MinEdge edge/4. Try others.
here = fileparts(fileparts(mfilename('fullpath')));
lam = physconst('LightSpeed')/9.41e9;
for cfg = [3 2; 3 1.5; 2.9 4; 3.1 4]'
    edge = cfg(1)*lam; mn = edge/cfg(2);
    p = platform; p.FileName = fullfile(here, 'fremm_142m.stl'); p.Units = 'm';
    m = mesh(p, MaxEdgeLength = edge, MinEdgeLength = mn);
    s = rcs(p, 9.41e9, 0:36:359, 0.5, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto");
    fprintf('edge %.1f lambda, min edge/%.1f: %d tris, NaN %d of 10, median %.1f dBsm\n', cfg(1), cfg(2), m.NumTriangles, sum(isnan(s)), 10*log10(median(s(~isnan(s)))));
end
