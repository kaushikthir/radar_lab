% Step 1b: same plate check, but with meshes split by subdivide.py and used
% as-is (UseFileAsMesh=true), the path used for the ships. Writes step1b_mesh.csv.
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
c = physconst('LightSpeed'); f = 9.41e9; lam = c/f; k = 2*pi/lam; a = 0.5;
az = 0:0.05:30; x = k*a*sind(az)/pi;
sn = ones(size(x)); nz = x ~= 0; sn(nz) = sin(pi*x(nz))./(pi*x(nz));
exact = 4*pi*a^4/lam^2 * cosd(az).^2 .* sn.^2;
nulls = asind((1:4)*lam/a);
win = {az <= nulls(1)/2, az > nulls(1) & az < nulls(2), az > nulls(2) & az < nulls(3), az > nulls(3) & az < nulls(4)};
files = {'plate_sub_lambda_over_1', 'plate_sub_lambda_over_2', 'plate_sub_lambda_over_5', 'plate_sub_nonconforming'};
rows = {};
for i = 1:numel(files)
    p = platform(FileName = fullfile(here, [files{i} '.stl']), Units = 'm', UseFileAsMesh = true);
    n = size(stlread(fullfile(here, [files{i} '.stl'])).ConnectivityList, 1);
    tic; s = rcs(p, f, az, 0, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto"); tRun = toc;
    s = s(:).'; e = zeros(1, 4);
    for w = 1:4, e(w) = 10*log10(max(s(win{w}))) - 10*log10(max(exact(win{w}))); end
    fprintf('%-26s %6d tris %6.1f s  err peak %+.2f sl1 %+.2f sl2 %+.2f sl3 %+.2f dB\n', files{i}, n, tRun, e);
    rows(end+1, :) = {files{i}, n, tRun, e(1), e(2), e(3), e(4)}; %#ok<AGROW>
end
writetable(cell2table(rows, 'VariableNames', {'mesh', 'triangles', 'runtime_s', 'err_peak_db', 'err_sl1_db', 'err_sl2_db', 'err_sl3_db'}), fullfile(here, 'step1b_mesh.csv'));
% Feasibility: subdivided commando, 36 angles.
p = platform(FileName = fullfile(here, 'ship1_commando_8m_sub.stl'), Units = 'm', UseFileAsMesh = true);
tic; s = rcs(p, f, 0:10:350, 0.5, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto"); t36 = toc;
fprintf('commando subdivided, 36 angles: %.1f s, NaN %d, median %.2f dBsm\n', t36, nnz(isnan(s)), 10*log10(median(s)));
