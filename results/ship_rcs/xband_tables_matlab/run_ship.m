function run_ship(name, pol, azStep, edge, chunk, el)
% Step 4: X-band PO RCS of one ship STL vs azimuth at 0.5 deg elevation.
%   run_ship('ship1_commando_8m', "HH", 0.1, 0.031859)
% MinEdgeLength = edge/4: without it MATLAB's remesher made ~1 mm triangles
% on the commando and rcs returned NaN (diag/).
% Works in chunks (default 360 angles; 5th arg) saved to parts/. Memory grows
% with angles per call: 360 got ships 2-3 OOM-killed at 17-28 GB, so they use 10.
% Chunks are saved to parts/, so a killed run resumes where
% it stopped. Writes <name>_<pol>.csv (az_deg, sigma_m2) and appends to runs.log.
if nargin < 5, chunk = 360; end
% el = elevation in deg (default 0.5, marine radar). Other values (e.g. 15 to
% match the ONERA airborne look-down) get an _el<el> suffix on the csv and parts.
if nargin < 6, el = 0.5; end
if el == 0.5, tag = ''; else, tag = sprintf('_el%g', el); end
here = fileparts(mfilename('fullpath'));
f = 9.41e9; az = 0:azStep:(360 - azStep);
partDir = fullfile(here, 'parts'); if ~exist(partDir, 'dir'), mkdir(partDir); end
p = platform; p.FileName = fullfile(here, [name '.stl']); p.Units = 'm';
t0 = tic; m = mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge/4); tMesh = toc(t0);
fprintf('%s: meshed to %d triangles (edge %.4f m) in %.1f s\n', name, m.NumTriangles, edge, tMesh);
nChunks = ceil(numel(az)/chunk); sig = nan(numel(az), 1); tRcs = 0;
for c = 1:nChunks
    idx = (c-1)*chunk + 1 : min(c*chunk, numel(az));
    fn = fullfile(partDir, sprintf('%s_%s%s_step%g_edge%.4f_chunk%d_part%03d.mat', name, pol, tag, azStep, edge, chunk, c));
    if exist(fn, 'file')
        S = load(fn); sig(idx) = S.s; tRcs = tRcs + S.t;
        fprintf('chunk %d/%d: loaded\n', c, nChunks); continue
    end
    t1 = tic;
    s = rcs(p, f, az(idx), el, Solver = "PO", Polarization = pol, Scale = "linear", UseGPU = "auto");
    t = toc(t1); s = s(:); sig(idx) = s; tRcs = tRcs + t;
    if all(isnan(s)), error('run_ship:allNaN', '%s: chunk %d is all NaN (bad remesh, %d triangles); try another edge', name, c, m.NumTriangles); end
    save(fn, 's', 't');
    fprintf('chunk %d/%d: %.1f s\n', c, nChunks, t);
end
writetable(table(az(:), sig, 'VariableNames', {'az_deg', 'sigma_m2'}), ...
    fullfile(here, sprintf('%s_%s%s.csv', name, pol, tag)));
msg = sprintf('%s %s%s el %g az step %.2f (%d angles): %d triangles, edge %.4f m, mesh %.1f s, rcs %.1f s, median %.2f dBsm\n', ...
    name, pol, tag, el, azStep, numel(az), m.NumTriangles, edge, tMesh, tRcs, 10*log10(median(sig)));
fprintf('%s', msg);
fid = fopen(fullfile(here, 'runs.log'), 'a'); fprintf(fid, '%s %s', char(datetime('now')), msg); fclose(fid);
end
