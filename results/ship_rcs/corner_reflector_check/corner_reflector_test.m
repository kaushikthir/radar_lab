% Trihedral corner reflector: MATLAB rcs vs the Navtech calculator,
% sigma = 4 pi L^4 / (3 lambda^2), L = 0.09786 m (0.39 m^2 X, 24.98 m^2 W).
% PO = single bounce (the solver used for the ship tables); MoM = full-wave.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
c = physconst('LightSpeed');
L = 0.09786;                          % edge from the corner [m]
elAxis = asind(1 / sqrt(3));          % 35.26 deg: looking straight into the corner
az = 0:1:90;                          % sweep across the corner, el = elAxis

% --- 1. Geometry: three right-angle triangles meeting at the origin ---
V = [0 0 0; L 0 0; 0 L 0; 0 0 L];
F = [1 2 3; 1 3 4; 1 4 2];            % z = 0, x = 0, y = 0 faces
stl = fullfile(here, 'corner_reflector.stl');
stlwrite(triangulation(F, V), stl);
p = platform; p.FileName = stl; p.Units = 'm';

figure('Name', 'Corner reflector', 'Position', [50 500 600 500]);
show(p); hold on;
d = [1 1 1] / sqrt(3) * 0.15;
quiver3(0, 0, 0, d(1), d(2), d(3), 0, 'r', 'LineWidth', 2);
text(d(1), d(2), d(3), '  radar (az 45, el 35.26)', 'Color', 'r');
title(sprintf('Trihedral corner reflector, L = %.5f m', L)); drawnow;

% --- 2. Runs: {label, f [Hz], solver, edge [m], azimuths} ---
runs = {
    'X-band PO',  9.5e9,  "PO",  c / 9.5e9 / 4,   az
    'W-band PO',  76.5e9, "PO",  c / 76.5e9 / 2,  az
    'X-band MoM', 9.5e9,  "MoM", c / 9.5e9 / 10,  25:5:65
};
res = struct('label', {}, 'f', {}, 'az', {}, 'sigma', {}, 'theory', {}, 'seconds', {});
fid = fopen(fullfile(here, 'results.txt'), 'w');

for k = 1:size(runs, 1)
    [label, f, solver, edge, a] = runs{k, :};
    lam = c / f;
    theory = 4 * pi * L^4 / (3 * lam^2);
    D = norm(max(V) - min(V)); R = 10 * 2 * D^2 / lam;   % 10x far-field distance
    fprintf('\n=== %s: f = %.2f GHz, lambda = %.5f m, theory = %.3f m^2 (%.2f dBsm)\n', ...
        label, f / 1e9, lam, theory, 10 * log10(theory));

    figure('Name', [label ' mesh'], 'Position', [700 500 600 500]);
    mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge / 4);
    title(sprintf('%s mesh, edge %.2f mm', label, edge * 1e3)); drawnow;

    t0 = tic;
    try
        s = rcs(p, f, a, elAxis, Solver = solver, Polarization = "HH", ...
            Scale = "linear", UseGPU = "auto", Range = R);
    catch err
        fprintf('Range not accepted (%s); running without it\n', err.message);
        s = rcs(p, f, a, elAxis, Solver = solver, Polarization = "HH", Scale = "linear");
    end
    t = toc(t0); s = s(:)';
    [peak, i] = max(s);
    msg = sprintf('%-11s peak %.4g m^2 (%.2f dBsm) at az %g | theory %.4g m^2 (%.2f dBsm) | diff %+.1f dB | at az 45: %.4g m^2 | %.1f s\n', ...
        label, peak, 10 * log10(peak), a(i), theory, 10 * log10(theory), ...
        10 * log10(peak / theory), s(a == 45), t);
    fprintf('%s', msg); fprintf(fid, '%s', msg);
    res(end + 1) = struct('label', label, 'f', f, 'az', a, 'sigma', s, 'theory', theory, 'seconds', t);
    writetable(table(a(:), s(:), 'VariableNames', {'az_deg', 'sigma_m2'}), ...
        fullfile(here, [strrep(label, ' ', '_') '.csv']));
end
fclose(fid);

% --- 3. Plot: each run against its theory line ---
figure('Name', 'RCS vs theory', 'Position', [350 50 900 450]); hold on; grid on;
colors = lines(numel(res));
for k = 1:numel(res)
    plot(res(k).az, 10 * log10(res(k).sigma), '-o', 'Color', colors(k, :), ...
        'MarkerSize', 3, 'DisplayName', res(k).label);
    yline(10 * log10(res(k).theory), '--', 'Color', colors(k, :), ...
        'DisplayName', sprintf('%s theory %.2f m^2', res(k).label, res(k).theory));
end
xlabel('azimuth [deg] (45 = straight into the corner)'); ylabel('RCS [dBsm]');
title(sprintf('Corner reflector L = %.5f m at el %.2f deg', L, elAxis));
legend('Location', 'southoutside', 'NumColumns', 2);
saveas(gcf, fullfile(here, 'rcs_vs_theory.png'));
fprintf('\nDONE. Results in %s\n', fullfile(here, 'results.txt'));
