d = fileparts(mfilename('fullpath')); up = fileparts(d); f = 9.41e9; lam = physconst('LightSpeed')/f;
tryit = @(lbl, p) fprintf('%-40s %s\n', lbl, mat2str(rcs(p, f, [0 90], 0.5, Solver="PO", Polarization="HH", Scale="linear"), 4));
% 1 raw commando mesh, no remesh
p = platform(FileName=fullfile(up,'ship1_commando_8m.stl'), Units='m', UseFileAsMesh=true); tryit('commando raw (UseFileAsMesh)', p);
% 2 closed box 1 x 0.5 x 0.5 m
[X,Y,Z] = ndgrid([0 1],[0 0.5],[0 0.5]); V = [X(:) Y(:) Z(:)]; K = convhull(V);
stlwrite(triangulation(K, V), fullfile(d,'box.stl'));
p = platform(FileName=fullfile(d,'box.stl'), Units='m'); mesh(p, MaxEdgeLength=lam); tryit('closed box, edge lambda', p);
% 3 commando with merged vertices
TR = stlread(fullfile(up,'ship1_commando_8m.stl'));
[Vu,~,ic] = uniquetol(TR.Points, 1e-7, 'ByRows', true, 'DataScale', 1);
F = ic(TR.ConnectivityList); F = F(F(:,1)~=F(:,2) & F(:,2)~=F(:,3) & F(:,1)~=F(:,3), :);
stlwrite(triangulation(F, Vu), fullfile(d,'commando_merged.stl'));
p = platform(FileName=fullfile(d,'commando_merged.stl'), Units='m', UseFileAsMesh=true); tryit('commando merged raw', p);
p = platform(FileName=fullfile(d,'commando_merged.stl'), Units='m'); mesh(p, MaxEdgeLength=lam); tryit('commando merged, edge lambda', p);
