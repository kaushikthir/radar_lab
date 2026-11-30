% Bisect the MATLAB-remeshed commando for triangles that make PO return NaN.
d = fileparts(mfilename('fullpath')); f = 9.41e9;
TR = stlread(fullfile(d,'commando_matlabmesh.stl')); P = TR.Points; T = TR.ConnectivityList;
fn = fullfile(d,'sub.stl');
isbad = @(idx) any(isnan(po(T(idx,:), P, fn, f)));
idx = (1:size(T,1))';
while numel(idx) > 1
    h = idx(1:floor(end/2)); g = idx(floor(end/2)+1:end);
    if isbad(h), idx = h; elseif isbad(g), idx = g; else, fprintf('NaN needs both halves (%d tris)\n', numel(idx)); break; end
    fprintf('%d\n', numel(idx));
end
for i = idx(:)'
    v = P(T(i,:),:); fprintf('tri %d:\n', i); disp(v);
    n = cross(v(2,:)-v(1,:), v(3,:)-v(1,:)); fprintf('area %.4g normal %s\n', norm(n)/2, mat2str(n/norm(n),4));
end
function s = po(t, P, fn, f)
    [u,~,j] = unique(t(:)); tt = reshape(j, size(t));
    stlwrite(triangulation(tt, P(u,:)), fn);
    p = platform(FileName=fn, Units='m', UseFileAsMesh=true);
    s = rcs(p, f, [0 90], 0.5, Solver="PO", Polarization="HH", Scale="linear");
end
