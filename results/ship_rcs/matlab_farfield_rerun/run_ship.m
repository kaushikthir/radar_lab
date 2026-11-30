function run_ship(name, pol, azStep, edge, chunk, el, fGHz)
% PO RCS of one ship STL vs azimuth, with the field evaluated in the FAR FIELD.
%   run_ship('commando_8m', "HH", 1, 0.031859, 360, 0.5, 76.5)
% Why: rcs() evaluates the scattered field at a default distance ('Range') that is inside
% the far field for large objects, so big reflections came out too low (2 m plate at 76.5 GHz:
% -16 dB; 8 m plate at 9.41 GHz: -2.6 dB). Here Range = 10 x 2 D^2 / lambda, D = bounding-box
% diagonal of the STL (diag/range_test.log and sphere_facets.log in ../matlab_accuracy_tests).
% MinEdgeLength = edge/4 (avoids ~1 mm triangles -> NaN). Chunks saved to parts/, resumable.
% Stops if a chunk is all NaN (MATLAB's remesher sometimes makes a bad mesh).
% Writes <name>_<pol>_el<el>_<f>GHz.csv (az_deg, sigma_m2) and appends to runs.log.
here = fileparts(mfilename('fullpath'));
f = fGHz * 1e9; lam = physconst('LightSpeed') / f;
az = 0:azStep:(360 - azStep);
tag = sprintf('el%g_%gGHz', el, fGHz);
partDir = fullfile(here, 'parts'); if ~exist(partDir, 'dir'), mkdir(partDir); end
stl = fullfile(here, [name '.stl']);
V = stlread(stl).Points; D = norm(max(V) - min(V)); R = 10 * 2 * D^2 / lam;
p = platform; p.FileName = stl; p.Units = 'm';
t0 = tic; m = mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge/4); tMesh = toc(t0);
fprintf('%s %s: %d triangles (edge %.4f m), D %.1f m, Range %.3g m, %.1f s\n', name, tag, m.NumTriangles, edge, D, R, tMesh);
nChunks = ceil(numel(az)/chunk); sig = nan(numel(az), 1); tRcs = 0;
for c = 1:nChunks
    idx = (c-1)*chunk + 1 : min(c*chunk, numel(az));
    fn = fullfile(partDir, sprintf('%s_%s_%s_step%g_edge%.4f_chunk%d_part%03d.mat', name, pol, tag, azStep, edge, chunk, c));
    if exist(fn, 'file')
        S = load(fn); sig(idx) = S.s; tRcs = tRcs + S.t;
        fprintf('chunk %d/%d: loaded\n', c, nChunks); continue
    end
    t1 = tic;
    s = rcs(p, f, az(idx), el, Solver = "PO", Polarization = pol, Scale = "linear", UseGPU = "auto", Range = R);
    t = toc(t1); s = s(:); sig(idx) = s; tRcs = tRcs + t;
    if all(isnan(s)), error('run_ship:allNaN', '%s: chunk %d is all NaN (bad remesh, %d triangles); try another edge', name, c, m.NumTriangles); end
    save(fn, 's', 't');
    fprintf('chunk %d/%d: %.1f s\n', c, nChunks, t);
end
out = sprintf('%s_%s_%s.csv', name, pol, tag);
writetable(table(az(:), sig, 'VariableNames', {'az_deg', 'sigma_m2'}), fullfile(here, out));
msg = sprintf('%s %s %s az step %.2f (%d angles): %d triangles, edge %.4f m, Range %.3g m, mesh %.1f s, rcs %.1f s, median %.2f dBsm, NaN %d\n', ...
    name, pol, tag, azStep, numel(az), m.NumTriangles, edge, R, tMesh, tRcs, 10*log10(median(sig, 'omitnan')), sum(isnan(sig)));
fprintf('%s', msg);
fid = fopen(fullfile(here, 'runs.log'), 'a'); fprintf(fid, '%s %s', char(datetime('now')), msg); fclose(fid);
end
