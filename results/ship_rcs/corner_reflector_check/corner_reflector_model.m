% Build and show the trihedral corner reflector with its measurements. No RCS runs.
% Navtech calculator: L = 0.09786 m, sigma = 4 pi L^4 / (3 lambda^2).

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
c = physconst('LightSpeed');
L = 0.09786;                          % edge from the corner [m]
elAxis = asind(1 / sqrt(3));          % 35.26 deg: symmetry axis of the corner

% Three right-angle triangles meeting at the origin O
V = [0 0 0; L 0 0; 0 L 0; 0 0 L];     % O, A (x), B (y), C (z)
F = [1 2 3; 1 3 4; 1 4 2];            % faces OAB (z = 0), OBC (x = 0), OCA (y = 0)
stl = fullfile(here, 'corner_reflector.stl');
stlwrite(triangulation(F, V), stl);
p = platform; p.FileName = stl; p.Units = 'm';

% Measurements
mm = 1e3;
hyp = L * sqrt(2);                    % outer edge of each face (A-B, B-C, C-A)
faceArea = L^2 / 2;
aperture = sqrt(3) / 2 * L^2;         % projected area of the opening seen along the axis
fprintf('Trihedral corner reflector\n');
fprintf('  inner edges OA = OB = OC   L        = %.2f mm\n', L * mm);
fprintf('  outer edges AB = BC = CA   L*sqrt2  = %.2f mm\n', hyp * mm);
fprintf('  angles between faces                = 90 deg\n');
fprintf('  area per face              L^2/2    = %.1f cm^2\n', faceArea * 1e4);
fprintf('  opening seen along axis   (sqrt3/2)L^2 = %.1f cm^2\n', aperture * 1e4);
fprintf('  look direction (symmetry axis)      = az 45 deg, el %.2f deg\n', elAxis);
for f = [9.5e9 76.5e9]
    lam = c / f;
    fprintf('  %5.1f GHz: lambda = %.3f mm, L = %.1f lambda, theory sigma = %.3f m^2 (%.2f dBsm)\n', ...
        f / 1e9, lam * mm, L / lam, 4 * pi * L^4 / (3 * lam^2), 10 * log10(4 * pi * L^4 / (3 * lam^2)));
end

% 3D view with dimensions
figure('Name', 'Corner reflector model', 'Position', [100 200 900 700]);
patch('Faces', F, 'Vertices', V * mm, 'FaceColor', [0.75 0.8 0.9], ...
    'EdgeColor', 'k', 'LineWidth', 1.5, 'FaceAlpha', 0.85);
hold on; axis equal; grid on; view(135, 25);
xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
names = {'O', 'A', 'B', 'C'};
for k = 1:4
    plot3(V(k, 1) * mm, V(k, 2) * mm, V(k, 3) * mm, 'ko', 'MarkerFaceColor', 'k');
    text(V(k, 1) * mm, V(k, 2) * mm, V(k, 3) * mm + 4, names{k}, 'FontSize', 14, 'FontWeight', 'bold');
end
lab = @(P, Q, s) text(mean([P(1) Q(1)]) * mm, mean([P(2) Q(2)]) * mm, mean([P(3) Q(3)]) * mm, s, ...
    'FontSize', 11, 'Color', [0 0 0.6], 'BackgroundColor', 'w');
lab(V(1, :), V(2, :), sprintf('OA = %.2f mm', L * mm));
lab(V(1, :), V(3, :), sprintf('OB = %.2f mm', L * mm));
lab(V(1, :), V(4, :), sprintf('OC = %.2f mm', L * mm));
lab(V(2, :), V(3, :), sprintf('AB = %.2f mm', hyp * mm));
lab(V(3, :), V(4, :), sprintf('BC = %.2f mm', hyp * mm));
lab(V(4, :), V(2, :), sprintf('CA = %.2f mm', hyp * mm));
d = [1 1 1] / sqrt(3) * 140;
quiver3(0, 0, 0, d(1), d(2), d(3), 0, 'r', 'LineWidth', 2.5, 'MaxHeadSize', 0.4);
text(d(1), d(2), d(3), sprintf('  radar look direction\n  az 45, el %.2f', elAxis), 'Color', 'r', 'FontSize', 11);
title(sprintf('Trihedral corner reflector, L = %.2f mm (90 deg between faces)', L * mm));

% Same geometry as MATLAB's rcs solver sees it
figure('Name', 'MATLAB platform view', 'Position', [1050 200 600 500]);
show(p); title('MATLAB platform (input to rcs)');
