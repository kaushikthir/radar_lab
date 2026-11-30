% Step 1: validate rcs(platform, ..., Solver="PO") against the exact square-plate
% formula at 9.41 GHz, and find the coarsest MaxEdgeLength within 0.5 dB.
% Run: matlab -batch "run('step1_plate.m')"   -> step1_plate.csv, step1_mesh.csv
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
c = physconst('LightSpeed'); f = 9.41e9; lam = c/f; k = 2*pi/lam; a = 0.5;

% Plate in the y-z plane (normal +x), centred, two triangles, metres.
P = [0 -a/2 -a/2; 0 a/2 -a/2; 0 a/2 a/2; 0 -a/2 a/2];
stlwrite(triangulation([1 2 3; 1 3 4], P), fullfile(here, 'plate_0p5m.stl'));

az = 0:0.05:30;
x = k*a*sind(az)/pi;
sn = ones(size(x)); nz = x ~= 0; sn(nz) = sin(pi*x(nz))./(pi*x(nz));
exact = 4*pi*a^4/lam^2 * cosd(az).^2 .* sn.^2;            % textbook

% Lobe windows from the exact nulls: sin(az) = m*lam/a.
nulls = asind((1:4)*lam/a);
win = {az <= nulls(1)/2, az > nulls(1) & az < nulls(2), ...
       az > nulls(2) & az < nulls(3), az > nulls(3) & az < nulls(4)};
lobeNames = {'peak', 'sidelobe1', 'sidelobe2', 'sidelobe3'};

fracs = [1 2 5 10];
gpuOK = canUseGPU();
fprintf('lambda = %.5f m, GPU available: %d\n', lam, gpuOK);
rows = {}; curves = exact(:);
for fr = fracs
    edge = lam/fr;
    p = platform; p.FileName = fullfile(here, 'plate_0p5m.stl'); p.Units = 'm';
    m = mesh(p, MaxEdgeLength = edge);
    if fr == fracs(1), disp(m), end
    nTri = m.NumTriangles;
    tic;
    s = rcs(p, f, az, 0, Solver = "PO", Polarization = "HH", Scale = "linear", ...
            UseGPU = "auto");
    tRun = toc;
    s = s(:).';
    curves(:, end+1) = s(:); %#ok<AGROW>
    errs = zeros(1, 4);
    for w = 1:4
        errs(w) = 10*log10(max(s(win{w}))) - 10*log10(max(exact(win{w})));
    end
    fprintf('edge lambda/%-2d = %.4f m: %6d triangles, %6.2f s, err peak %+.2f, sl1 %+.2f, sl2 %+.2f, sl3 %+.2f dB\n', ...
        fr, edge, nTri, tRun, errs);
    rows(end+1, :) = {fr, edge, nTri, tRun, errs(1), errs(2), errs(3), errs(4)}; %#ok<AGROW>
end
T = cell2table(rows, 'VariableNames', {'lambda_over', 'edge_m', 'triangles', 'runtime_s', ...
    'err_peak_db', 'err_sl1_db', 'err_sl2_db', 'err_sl3_db'});
writetable(T, fullfile(here, 'step1_mesh.csv'));
C = array2table([az(:) curves], 'VariableNames', ...
    [{'az_deg', 'exact_m2'}, arrayfun(@(r) sprintf('po_lambda_over_%d_m2', r), fracs, 'UniformOutput', false)]);
writetable(C, fullfile(here, 'step1_plate.csv'));
fprintf('exact peak %.1f m2 (%.2f dBsm)\n', exact(1), 10*log10(exact(1)));
