d = fileparts(mfilename('fullpath')); up = fileparts(d); f = 9.41e9; lam = physconst('LightSpeed')/f;
p = platform(FileName=fullfile(up,'ship1_commando_8m.stl'), Units='m'); m = mesh(p, MaxEdgeLength=lam);
P = m.Points; t = m.Triangles(1:3,:)'; tag = m.Triangles(4,:);
fprintf('tags: %s\n', mat2str(unique(tag)));
fprintf('repeated-index tris %d\n', nnz(t(:,1)==t(:,2)|t(:,2)==t(:,3)|t(:,1)==t(:,3)));
s = sort(t,2); [~,iu] = unique(s,'rows'); fprintf('duplicate tris %d\n', size(t,1)-numel(iu));
e = [vecnorm(P(:,t(:,1))-P(:,t(:,2))); vecnorm(P(:,t(:,2))-P(:,t(:,3))); vecnorm(P(:,t(:,3))-P(:,t(:,1)))];
fprintf('edge min %.3g max %.3g (lambda %.4f), >1.05 lambda: %d\n', min(e(:)), max(e(:)), lam, nnz(max(e)>1.05*lam));
A = 0.5*vecnorm(cross(P(:,t(:,2))-P(:,t(:,1)), P(:,t(:,3))-P(:,t(:,1))));
q = 4*sqrt(3)*A ./ sum(e.^2); fprintf('quality min %.3g, <0.01: %d\n', min(q), nnz(q<0.01));
used = false(1,size(P,2)); used(t(:)) = true; fprintf('unused points %d\n', nnz(~used));
% Same triangles as a fixed mesh: does PO still give NaN?
stlwrite(triangulation(t, P'), fullfile(d,'commando_matlabmesh.stl'));
p2 = platform(FileName=fullfile(d,'commando_matlabmesh.stl'), Units='m', UseFileAsMesh=true);
disp(rcs(p2, f, [0 90], 0.5, Solver="PO", Polarization="HH", Scale="linear"))
