here = pwd;
try, stlFileChecker(fullfile(here,'ship1_commando_8m.stl')), catch e, disp(e.message), end
p = platform; p.FileName = fullfile(here,'ship1_commando_8m.stl'); p.Units = 'm';
m = mesh(p, MaxEdgeLength = 0.0319);
fprintf('mesh points NaN: %d\n', nnz(isnan(m.Points)));
P = m.Points; t = m.Triangles(1:3,:);
A = 0.5*vecnorm(cross(P(:,t(2,:))-P(:,t(1,:)), P(:,t(3,:))-P(:,t(1,:))));
fprintf('mesh tris %d, zero area %d, min area %.3g\n', numel(A), nnz(A<1e-12), min(A));
s = rcs(p, 9.41e9, [0 90], 0.5, Solver="PO", Polarization="HH", Scale="linear", UseGPU="off");
disp(s)
