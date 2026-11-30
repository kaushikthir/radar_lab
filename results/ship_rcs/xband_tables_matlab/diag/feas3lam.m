% Triangle count, NaN check, time and memory for the big ships at 3 lambda.
here = fileparts(fileparts(mfilename('fullpath')));
lam = physconst('LightSpeed')/9.41e9; edge = 3*lam;
for name = ["pha_80m" "fremm_142m" "dtmb_152m"]
    p = platform; p.FileName = fullfile(here, name + ".stl"); p.Units = 'm';
    t0 = tic; m = mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge/4); tm = toc(t0);
    t1 = tic; s = rcs(p, 9.41e9, 0:36:359, 0.5, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto"); tr = toc(t1);
    [~, sysm] = memory_linux();
    fprintf('%s edge 3 lambda: %d tris, mesh %.0f s, 10 angles %.0f s, NaN %d, median %.1f dBsm, RSS %.1f GB\n', name, m.NumTriangles, tm, tr, sum(isnan(s)), 10*log10(median(s)), sysm);
end
function [a, b] = memory_linux()
    [~, r] = system(sprintf('grep VmHWM /proc/%d/status', feature('getpid'))); a = 0; b = sscanf(r, 'VmHWM: %f') / 1e6;
end
