% W-band (76.5 GHz) corner reflector with the FMM solver (full-wave, includes bounces).
% One angle, straight into the corner. Target: Navtech 4 pi L^4 / (3 lambda^2) = 25.0 m^2.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
c = physconst('LightSpeed');
L = 0.09786;
f = 76.5e9; lam = c / f;
edge = lam / 6;                       % mesh size; lambda/10 is the stricter check
elAxis = asind(1 / sqrt(3));          % 35.26 deg
theory = 4 * pi * L^4 / (3 * lam^2);

V = [0 0 0; L 0 0; 0 L 0; 0 0 L];
F = [1 2 3; 1 3 4; 1 4 2];
stl = fullfile(here, 'corner_reflector.stl');
stlwrite(triangulation(F, V), stl);
p = platform; p.FileName = stl; p.Units = 'm';

figure('Name', 'W-band FMM mesh', 'Position', [100 300 700 550]);
m = mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge / 4);
mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge / 4);
title(sprintf('W-band mesh, edge %.2f mm (lambda/6), %d triangles', edge * 1e3, m.NumTriangles)); drawnow;
fprintf('76.5 GHz, lambda %.3f mm, edge %.3f mm, %d triangles, theory %.2f m^2 (%.2f dBsm)\n', ...
    lam * 1e3, edge * 1e3, m.NumTriangles, theory, 10 * log10(theory));

out = fullfile(here, 'results_wband_fmm.txt');
D = norm(max(V) - min(V)); R = 10 * 2 * D^2 / lam;
t0 = tic;
try
    s = rcs(p, f, 45, elAxis, Solver = "FMM", Polarization = "HH", Scale = "linear", Range = R);
    t = toc(t0);
    msg = sprintf('W-band FMM  az 45: %.4g m^2 (%.2f dBsm) | theory %.4g m^2 (%.2f dBsm) | diff %+.1f dB | %d triangles, edge %.3f mm | %.1f s\n', ...
        s, 10 * log10(s), theory, 10 * log10(theory), 10 * log10(s / theory), m.NumTriangles, edge * 1e3, t);
catch err
    msg = sprintf('W-band FMM FAILED after %.1f s: %s\n', toc(t0), err.message);
end
fprintf('%s', msg);
fid = fopen(out, 'w'); fprintf(fid, '%s', msg); fclose(fid);
