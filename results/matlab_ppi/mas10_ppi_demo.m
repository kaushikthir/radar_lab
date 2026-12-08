%% MAS10 in MATLAB: radarScenario + radarTransceiver -> PPI
% Signal-level ideal FMCW with MAS10 numbers from radar.json. Ships are point
% scatterers with the SBR aspect-RCS tables. Run: matlab -batch mas10_ppi_demo
% Optional: set opt.<field> before running to override the defaults below.

if ~exist('opt', 'var'), opt = struct(); end
opt = withDefaults(opt, struct( ...
    'clutter', true, ...        % GIT sea clutter via clutterGenerator
    'clutterRange', 150, ...    % [m] clutter region radius (memory bound)
    'clutterRes', 2, ...        % [m] clutter patch spacing (memory bound)
    'noise', true, ...          % receiver thermal noise
    'noiseFigure', 0, ...       % [dB] MAS10 value unknown; 0 = ideal
    'oversample', 4, ...        % fs / B; below ~4 MATLAB's fractional delay loses echo power
    'radarHeight', 2, ...       % [m] scene_runner default
    'extended', false, ...      % true: ship Dimensions -> MATLAB samples the hull (slow, full RCS per point)
    'tag', ''));

here = fileparts(mfilename('fullpath'));
repo = fullfile(here, '..', '..');
outDir = fullfile(here, 'out');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% Inputs from the repo
cfg  = readJsonc(fullfile(repo, 'fmcw_radar', 'configs', 'radar.json'));
rcsT = readJsonc(fullfile(repo, 'fmcw_radar', 'data', 'rcs_tables.json'));
stl  = jsondecode(fileread(fullfile(repo, 'results', 'ship_rcs', 'sbr', 'meshes', 'stl_info.json')));

c   = physconst('LightSpeed');
fc  = cfg.sensor.carrier_frequency_hz;
dR  = cfg.sensor.range_cell_m;
B   = c / (2 * dR);
T   = cfg.range.hann_waveform.chirp_duration_s;
Pt  = cfg.sensor.transmit_power_w;
G0  = 10 * log10(cfg.sensor.boresight_gain);
nSp = cfg.sensor.spokes_per_rotation;
rot = cfg.sensor.rotation_rate_hz;
nBins = round(cfg.sensor.max_range_m / dR);
lam = c / fc;
N   = ceil(opt.oversample * B * T);
fs  = N / T;
h   = opt.radarHeight;
dbPerCount = cfg.output.db_per_count;
dbOffset   = cfg.output.db_offset;
sea = cfg.clutter.sea_git;

% MAS10 antenna cuts, copied from TabulatedAntennaPattern::mas10Estimated()
azCut = [0 0; 0.5 -0.8; 0.95 -3; 1.3 -6.1; 1.6 -10.3; 1.9 -17.9; 2.1 -29; 3 -30; ...
         6 -32; 20 -32; 50 -29; 90 -45; 180 -40];
elCut = [0 0; 4 -0.7; 6 -1.7; 7.85 -3; 10 -5.2; 12 -7.9; 15 -14.7; 17.5 -27; ...
         25 -11.6; 37 -27.4; 48 -16.5; 65 -30.7; 82 -23.7; 120 -30; 180 -40];
gainDb = @(az, el) G0 + interp1(azCut(:,1), azCut(:,2), min(abs(az), 180)) ...
                      + interp1(elCut(:,1), elCut(:,2), min(abs(el), 180));

% Ships: aspect = angle between model +X and the line of sight to the radar
ships = struct( ...
    'label',   {'commando A', 'commando B', 'pha', 'fremm'}, ...
    'model',   {'commando', 'commando', 'pha', 'fremm'}, ...
    'mesh',    {'commando_8m', 'commando_8m', 'pha_80m', 'fremm_142m'}, ...
    'range',   {120, 620, 430, 830}, ...
    'bearing', {40, 300, 150, 225}, ...
    'aspect',  {90, 0, 45, 90});

shipCells = cell(1, numel(ships));
for i = 1:numel(ships)
    s = ships(i);
    m = stl.(s.mesh);
    s.bboxMin = m.min(:)';
    s.bboxMax = m.max(:)';
    s.bow = m.bow;
    s.table = rcsT.models.(s.model).table;
    s.rcs = interp1(s.table(:,1), s.table(:,2), s.aspect);
    s.yaw = s.bearing + 180 - s.aspect;
    s.z = (s.bboxMin(3) + s.bboxMax(3)) / 2;
    s.pos = [s.range * cosd(s.bearing), s.range * sind(s.bearing), s.z];
    s.view = viewName(s.bow, s.aspect);
    s.Pexp = NaN; s.Psim = NaN; s.spoke = NaN;
    shipCells{i} = s;
end
ships = [shipCells{:}];

%% Radar: radarTransceiver with an FMCW waveform and the MAS10 antenna
wav = phased.FMCWWaveform('SampleRate', fs, 'SweepTime', T, 'SweepBandwidth', B, ...
    'SweepDirection', 'Up', 'OutputFormat', 'Sweeps', 'NumSweeps', 1);

azGrid = [-180:1:-11, -10:0.05:10, 11:1:180];
elGrid = [-90:1:-21, -20:0.25:20, 21:1:90];
[AZ, EL] = meshgrid(azGrid, elGrid);
ant = phased.CustomAntennaElement('AzimuthAngles', azGrid, 'ElevationAngles', elGrid, ...
    'MagnitudePattern', gainDb(AZ, EL), 'PhasePattern', zeros(size(AZ)));

rdr = radarTransceiver('Waveform', wav, 'MechanicalScanMode', 'Circular', ...
    'MechanicalScanRate', 360 * rot, 'InitialMechanicalScanAngle', 0, 'NumRepetitions', 1);
rdr.Transmitter.PeakPower = Pt;
rdr.Transmitter.Gain = 0;
rdr.TransmitAntenna.Sensor = ant;
rdr.ReceiveAntenna.Sensor = ant;
rdr.TransmitAntenna.OperatingFrequency = fc;
rdr.ReceiveAntenna.OperatingFrequency = fc;
rdr.TransmitAntenna.SensorGainMeasure = 'dB';
rdr.Receiver.Gain = 0;
rdr.Receiver.SampleRate = fs;
rdr.Receiver.NoiseFigure = opt.noiseFigure;
rdr.Receiver.ReferenceTemperature = ternary(opt.noise, 290, 1e-9);

%% Scenario
scene = radarScenario('UpdateRate', nSp * rot, 'StopTime', (nSp - 1) / (nSp * rot), ...
    'IsEarthCentered', false);
own = platform(scene, 'Position', [0 0 h]);
for i = 1:numel(ships)
    s = ships(i);
    az = [-180 -135 -90 -45 0 45 90 135 180];
    dBsm = 10 * log10(interp1(s.table(:,1), s.table(:,2), abs(az)));
    ctr = (s.bboxMin + s.bboxMax) / 2;
    dims = struct('Length', s.bboxMax(1) - s.bboxMin(1), 'Width', s.bboxMax(2) - s.bboxMin(2), ...
        'Height', s.bboxMax(3) - s.bboxMin(3), 'OriginOffset', [-ctr(1) -ctr(2) 0]);
    args = {'Position', s.pos, 'Orientation', quaternion([s.yaw 0 0], 'eulerd', 'ZYX', 'frame'), ...
        'Signatures', {rcsSignature('Pattern', [dBsm; dBsm], 'Azimuth', az, 'Elevation', [-90 90])}};
    if opt.extended, args = [args, {'Dimensions', dims}]; end
    platform(scene, args{:});
end
own.Sensors = {rdr};
if opt.clutter
    seaSurface(scene, 'Boundary', 1.1 * cfg.sensor.max_range_m * [-1 1; -1 1], ...
        'RadarReflectivity', surfaceReflectivitySea('Model', 'GIT', 'SeaState', sea.sea_state, ...
        'Polarization', sea.polarisation, 'Speckle', 'Rayleigh'));
    clutterGenerator(scene, rdr, 'Resolution', opt.clutterRes, ...
        'RangeLimit', opt.clutterRange, 'UseBeam', true);
end

%% Run one rotation: receive IQ per spoke, dechirp, window, range FFT
xref = wav();
w = hann(N, 'periodic');
P = zeros(nSp, nBins, 'single');
mech = zeros(nSp, 1);
k = 0;
t0 = tic;
while advance(scene)
    k = k + 1;
    [iq, rc] = receive(scene);
    X = fft(dechirp(iq{1}, xref) .* w);
    P(k, :) = single(abs(X(1:nBins)).^2 / sum(w)^2);   % [W]: a tone of power p peaks at p
    mech(k) = rc.MechanicalAngle;
    if mod(k, 25) == 0
        fprintf('spoke %3d/%d  %.0f s\n', k, nSp, toc(t0));
    end
end
runTime = toc(t0);
C = uint8(min(max(round((10 * log10(double(P)) - dbOffset) / dbPerCount), 0), 255));
rangeAxis = (0:nBins - 1) * dR;

%% Check: peak per ship vs the radar equation at the nearest spoke
fprintf('\n%-11s %6s %7s %7s %9s %9s %7s\n', 'ship', 'R [m]', 'brg', 'sigma', 'eq [dBW]', 'sim [dBW]', 'diff');
for i = 1:numel(ships)
    s = ships(i);
    R = norm(s.pos - [0 0 h]);
    [~, ks] = min(abs(wrapTo180(mech - s.bearing)));
    elOff = asind((s.pos(3) - h) / R);
    Pexp = Pt * (10^(gainDb(wrapTo180(mech(ks) - s.bearing), elOff) / 10))^2 * lam^2 * s.rcs / ((4*pi)^3 * R^4);
    kk = mod(ks + (-2:2) - 1, nSp) + 1;
    bb = max(1, round(R / dR) - 4):min(nBins, round(R / dR) + 6);
    Psim = max(P(kk, bb), [], 'all');
    ships(i).Pexp = Pexp;
    ships(i).Psim = double(Psim);
    ships(i).spoke = ks;
    fprintf('%-11s %6.0f %6.0f° %6.0f %9.1f %9.1f %+7.1f\n', s.label, R, s.bearing, s.rcs, ...
        10*log10(Pexp), 10*log10(Psim), 10*log10(double(Psim) / Pexp));
end
noiseBinW = 1.380649e-23 * 290 * 10^(opt.noiseFigure / 10) * fs * sum(w.^2) / sum(w)^2;
fprintf('\nrun %.0f s; noise per bin (kT0 F, Hann) %.1f dBW = %d counts\n', runTime, ...
    10*log10(noiseBinW), round((10*log10(noiseBinW) - dbOffset) / dbPerCount));

params = {
    'Carrier',          sprintf('%.1f GHz', fc / 1e9),                     'radar.json'
    'Range cell',       sprintf('%.3f m -> sweep B %.2f MHz', dR, B / 1e6), 'radar.json'
    'Chirp',            sprintf('%.0f us, sawtooth up, 1 per spoke', T * 1e6), 'radar.json hann_waveform (not confirmed MAS10)'
    'Sample rate',      sprintf('%.3f GHz complex (%g x B), %d samples', fs / 1e9, opt.oversample, N), 'MATLAB needs >= 4 x B'
    'Range processing', 'dechirp, periodic Hann, FFT, |X|^2 / (sum w)^2', 'assumption'
    'Tx power, gain',   sprintf('%.2f mW, %.1f dBi (EIRP %.1f dBm)', Pt * 1e3, G0, 10*log10(Pt * 1e3) + G0), 'radar.json'
    'Antenna',          'mas10Estimated az x el cuts (1.9 x 15.7 deg)', 'fmcw_radar TabulatedAntennaPattern'
    'Scan',             sprintf('%d spokes, %.0f Hz, CCW from +x', nSp, rot), 'radar.json; direction MATLAB'
    'Range',            sprintf('%.0f m, %d bins', cfg.sensor.max_range_m, nBins), 'radar.json'
    'Radar height',     sprintf('%.1f m above sea', h), 'scene_runner default'
    'Noise',            ternary(opt.noise, sprintf('kT0, NF %g dB -> %.1f dBW/bin', opt.noiseFigure, 10*log10(noiseBinW)), 'off'), 'NF unknown; 0 = ideal'
    'Sea clutter',      ternary(opt.clutter, sprintf('GIT SS%d %s, Rayleigh speckle, %g m patches to %g m', ...
                            sea.sea_state, sea.polarisation, opt.clutterRes, opt.clutterRange), 'off'), 'radar.json sea_git (K -> Rayleigh); patches memory-bound'
    'Targets',          'point scatterer at hull centre, aspect RCS', 'rcs_tables.json (SBR+PO)'
    'Counts',           sprintf('%.1f dB/count, offset %.0f dB', dbPerCount, dbOffset), 'radar.json (unconfirmed)'
    };

save(fullfile(outDir, ['ppi' opt.tag '.mat']), 'P', 'C', 'mech', 'rangeAxis', 'ships', 'params', 'opt', 'runTime', 'noiseBinW');

%% Figures
figScenario(ships, h, opt, cfg, params, fullfile(outDir, ['1_scenario' opt.tag '.png']));
figInputs(ships, azCut, elCut, G0, rcsT, fullfile(outDir, ['2_inputs' opt.tag '.png']));
figPpi(C, mech, dR, ships, cfg, opt, fullfile(outDir, ['3_ppi' opt.tag '.png']));
figProfiles(P, C, mech, rangeAxis, ships, noiseBinW, opt, dbOffset, dbPerCount, fullfile(outDir, ['4_bscan_profiles' opt.tag '.png']));
fprintf('figures in %s\n', outDir);

%% Local functions
function s = withDefaults(s, d)
    f = fieldnames(d);
    for i = 1:numel(f)
        if ~isfield(s, f{i}), s.(f{i}) = d.(f{i}); end
    end
end

function f = newFig(pos)
    f = figure('Visible', ternary(batchStartupOptionUsed, 'off', 'on'), 'Position', pos, 'Color', 'w');
    try, theme(f, 'light'); catch, end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end

function j = readJsonc(file)
    j = jsondecode(regexprep(fileread(file), '//[^\n]*', ''));
end

function v = viewName(bow, aspect)
    % bow axis from stl_info ("+X", "-X", "+Y") -> what the radar sees
    ax = regexp(bow, '[+-][XY]', 'match', 'once');
    bowAng = containers.Map({'+X', '-X', '+Y', '-Y'}, {0, 180, 90, -90});
    a = abs(wrapTo180(aspect - bowAng(ax)));
    if a < 22.5, v = 'bow-on';
    elseif a > 157.5, v = 'stern-on';
    else, v = sprintf('%.0f deg off bow', a);
    end
end

function [xy, bowXY] = shipOutline(s)
    lo = s.bboxMin; hi = s.bboxMax;
    corners = [lo(1) lo(2); hi(1) lo(2); hi(1) hi(2); lo(1) hi(2); lo(1) lo(2)];
    ax = regexp(s.bow, '[+-][XY]', 'match', 'once');
    ctr = (lo + hi) / 2;
    switch ax
        case '+X', b = [hi(1) ctr(2)];
        case '-X', b = [lo(1) ctr(2)];
        case '+Y', b = [ctr(1) hi(2)];
        otherwise, b = [ctr(1) lo(2)];
    end
    Rz = [cosd(s.yaw) -sind(s.yaw); sind(s.yaw) cosd(s.yaw)];
    xy = (Rz * corners')' + s.pos(1:2);
    bowXY = (Rz * b')' + s.pos(1:2);
end

function figScenario(ships, h, opt, cfg, params, file)
    f = newFig([0 0 1700 820]);
    ax = axes(f, 'Position', [0.04 0.08 0.44 0.84]); hold(ax, 'on'); axis(ax, 'equal');
    Rmax = cfg.sensor.max_range_m;
    th = linspace(0, 2*pi, 361);
    for r = 250:250:Rmax
        plot(ax, r*cos(th), r*sin(th), 'Color', [0.8 0.8 0.8]);
        text(ax, r*cosd(80), r*sind(80), sprintf('%d m', r), 'Color', [0.5 0.5 0.5], 'FontSize', 8);
    end
    if opt.clutter
        fill(ax, opt.clutterRange*cos(th), opt.clutterRange*sin(th), [0.75 0.87 1], ...
            'EdgeColor', [0.4 0.6 0.9], 'FaceAlpha', 0.6);
        text(ax, 0, -opt.clutterRange - 40, sprintf('sea clutter region (%g m)', opt.clutterRange), ...
            'HorizontalAlignment', 'center', 'Color', [0.2 0.4 0.8], 'FontSize', 8);
    end
    plot(ax, [0 Rmax], [0 0], ':', 'Color', [0.6 0.6 0.6]);
    text(ax, Rmax - 10, 15, 'spoke 0 (+x)', 'HorizontalAlignment', 'right', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
    quiver(ax, 0, 0, 120*cosd(30), 120*sind(30), 0, 'k', 'LineWidth', 1, 'MaxHeadSize', 0.8);
    text(ax, 130*cosd(35), 130*sind(35), 'scan CCW', 'FontSize', 8);
    plot(ax, 0, 0, 'kp', 'MarkerFaceColor', 'y', 'MarkerSize', 16);
    text(ax, 20, -25, sprintf('MAS10 at (0, 0, %.0f m)', h), 'FontWeight', 'bold', 'FontSize', 9);
    cols = lines(numel(ships));
    for i = 1:numel(ships)
        s = ships(i);
        [xy, bxy] = shipOutline(s);
        L = max(s.bboxMax(1:2) - s.bboxMin(1:2));
        sc = max(1, 25 / L);   % draw small ships enlarged so they stay visible
        xyD = (xy - s.pos(1:2)) * sc + s.pos(1:2);
        bD = (bxy - s.pos(1:2)) * sc + s.pos(1:2);
        fill(ax, xyD(:,1), xyD(:,2), cols(i,:), 'FaceAlpha', 0.5, 'EdgeColor', cols(i,:), 'LineWidth', 1.2);
        plot(ax, bD(1), bD(2), '^', 'Color', cols(i,:), 'MarkerFaceColor', cols(i,:), 'MarkerSize', 6);
        plot(ax, [0 s.pos(1)], [0 s.pos(2)], '--', 'Color', [cols(i,:) 0.5]);
        lbl = sprintf('%s (%.0f m long%s)\nR %d m, brg %d°, %s\naspect %d° from model +X, σ %.0f m²', ...
            s.label, L, ternary(sc > 1, sprintf(', drawn x%.0f', sc), ''), s.range, s.bearing, s.view, s.aspect, s.rcs);
        text(ax, s.pos(1) + 35, s.pos(2) + 35, lbl, 'FontSize', 8, 'Color', cols(i,:) * 0.8, 'BackgroundColor', [1 1 1 0.7]);
    end
    xlim(ax, [-Rmax Rmax] * 1.05); ylim(ax, [-Rmax Rmax] * 1.05);
    xlabel(ax, 'x [m]'); ylabel(ax, 'y [m]'); grid(ax, 'on'); box(ax, 'on');
    title(ax, 'radarScenario: top view (▲ = bow)');

    ax2 = axes(f, 'Position', [0.52 0.08 0.46 0.84]); axis(ax2, 'off');
    title(ax2, 'Parameters used', 'FontSize', 12);
    y = 0.97;
    text(ax2, 0, y, 'Parameter', 'FontWeight', 'bold'); text(ax2, 0.2, y, 'Value', 'FontWeight', 'bold');
    text(ax2, 0.66, y, 'Source', 'FontWeight', 'bold');
    for i = 1:size(params, 1)
        y = 0.97 - i * 0.062;
        text(ax2, 0, y, params{i,1}, 'FontSize', 9, 'VerticalAlignment', 'top');
        text(ax2, 0.2, y, params{i,2}, 'FontSize', 9, 'Interpreter', 'none', 'VerticalAlignment', 'top');
        text(ax2, 0.66, y, params{i,3}, 'FontSize', 8, 'Color', [0.35 0.35 0.35], 'Interpreter', 'none', 'VerticalAlignment', 'top');
    end
    xlim(ax2, [0 1]); ylim(ax2, [0 1]);
    exportgraphics(f, file, 'Resolution', 130);
    if batchStartupOptionUsed, close(f); end
end

function figInputs(ships, azCut, elCut, G0, rcsT, file)
    f = newFig([0 0 1500 420]);
    t = tiledlayout(f, 1, 3, 'Padding', 'compact');
    a = linspace(-10, 10, 2001);
    nexttile(t); plot(a, G0 + interp1(azCut(:,1), azCut(:,2), abs(a)), 'LineWidth', 1.3);
    grid on; xlabel('azimuth off boresight [deg]'); ylabel('gain [dBi]'); title('Antenna, azimuth cut');
    yline(G0 - 3, ':', '-3 dB');
    e = linspace(-40, 40, 801);
    nexttile(t); plot(e, G0 + interp1(elCut(:,1), elCut(:,2), abs(e)), 'LineWidth', 1.3);
    grid on; xlabel('elevation off boresight [deg]'); ylabel('gain [dBi]'); title('Antenna, elevation cut');
    yline(G0 - 3, ':', '-3 dB');
    nexttile(t); hold on;
    names = unique({ships.model}, 'stable');
    for i = 1:numel(names)
        tb = rcsT.models.(names{i}).table;
        plot(tb(:,1), 10*log10(tb(:,2)), '-o', 'LineWidth', 1.3, 'DisplayName', names{i});
    end
    grid on; xlabel('aspect from model +X [deg]'); ylabel('RCS [dBsm]'); xlim([0 180]); xticks(0:45:180);
    title('Aspect RCS (rcs\_tables.json, SBR+PO)'); legend('Location', 'best');
    exportgraphics(f, file, 'Resolution', 130);
    if batchStartupOptionUsed, close(f); end
end

function img = polarToGrid(C, mech, dR, xv, yv)
    % max over the range bins inside one pixel, so thin returns survive coarse pixels
    px = abs(xv(2) - xv(1));
    nb = max(1, round(px / dR));
    if nb > 1, C = movmax(C, [0 nb - 1], 2); end
    [X, Y] = meshgrid(xv, yv);
    r = hypot(X, Y);
    th = mod(atan2d(Y, X) - mech(1), 360);
    dth = 360 / numel(mech);
    k = mod(round(th / dth), numel(mech)) + 1;
    b = floor(r / dR) + 1;
    img = nan(size(X));
    ok = b <= size(C, 2);
    img(ok) = double(C(sub2ind(size(C), k(ok), b(ok))));
end

function figPpi(C, mech, dR, ships, cfg, opt, file)
    Rmax = cfg.sensor.max_range_m;
    f = newFig([0 0 1700 900]);
    v = double(C(C > 0));
    cl = [prctile(v, 5), max(v)];
    ax = axes(f, 'Position', [0.03 0.07 0.5 0.82]);
    xv = -Rmax:1:Rmax;
    img = polarToGrid(C, mech, dR, xv, xv);
    imagesc(ax, xv, xv, img, 'AlphaData', ~isnan(img)); set(ax, 'YDir', 'normal', 'Color', 'k');
    axis(ax, 'equal', 'tight'); colormap(ax, gray); clim(ax, cl);
    cb = colorbar(ax); cb.Label.String = 'counts (0-255)';
    hold(ax, 'on');
    for i = 1:numel(ships)
        plot(ax, ships(i).pos(1), ships(i).pos(2), 'o', 'Color', [1 0.3 0.3], 'MarkerSize', 14, 'LineWidth', 1);
        text(ax, ships(i).pos(1) + 30, ships(i).pos(2) - 30, ships(i).label, 'Color', [1 0.5 0.5], 'FontSize', 9);
    end
    plot(ax, 0, 0, 'yp', 'MarkerSize', 10, 'MarkerFaceColor', 'y');
    title(ax, sprintf('Full PPI (%d spokes x %d bins), 1 m pixels = max of bins; red = truth', size(C, 1), size(C, 2)), 'FontSize', 10);
    xlabel(ax, 'x [m]'); ylabel(ax, 'y [m]');

    pos = [0.56 0.5; 0.78 0.5; 0.56 0.06; 0.78 0.06];
    for i = 1:numel(ships)
        s = ships(i);
        hw = max(25, 0.8 * max(s.bboxMax(1:2) - s.bboxMin(1:2)));
        xz = s.pos(1) + (-hw:0.1:hw); yz = s.pos(2) + (-hw:0.1:hw);
        az = axes(f, 'Position', [pos(i,:) 0.2 0.36]);
        zi = polarToGrid(C, mech, dR, xz, yz);
        imagesc(az, xz, yz, zi); set(az, 'YDir', 'normal'); axis(az, 'equal', 'tight');
        colormap(az, gray); clim(az, cl); hold(az, 'on');
        [xy, bxy] = shipOutline(s);
        plot(az, xy(:,1), xy(:,2), 'r-', 'LineWidth', 1);
        plot(az, bxy(1), bxy(2), 'r^', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
        title(az, sprintf('%s, R %d m: %s (red = hull box)', s.label, s.range, s.view), 'FontSize', 9);
        xlabel(az, 'x [m]'); ylabel(az, 'y [m]');
    end
    sgtitle(f, sprintf('MATLAB radarTransceiver PPI with MAS10 parameters%s', ...
        ternary(opt.clutter, sprintf(', GIT sea clutter to %g m', opt.clutterRange), '')), 'FontWeight', 'bold');
    exportgraphics(f, file, 'Resolution', 130);
    if batchStartupOptionUsed, close(f); end
end

function figProfiles(P, C, mech, rangeAxis, ships, noiseBinW, opt, dbOffset, dbPerCount, file)
    f = newFig([0 0 1700 900]);
    t = tiledlayout(f, 2, 4, 'Padding', 'compact', 'TileSpacing', 'compact');
    ax = nexttile(t, [1 4]);
    imagesc(ax, mech, rangeAxis, double(C')); set(ax, 'YDir', 'normal');
    colormap(ax, gray); v = double(C(C > 0)); clim(ax, [prctile(v, 5) max(v)]);
    cb = colorbar(ax); cb.Label.String = 'counts';
    xlabel(ax, 'spoke azimuth [deg, CCW from +x]'); ylabel(ax, 'range [m]');
    title(ax, 'B-scan (range vs spoke), full resolution');
    hold(ax, 'on');
    for i = 1:numel(ships)
        plot(ax, ships(i).bearing, ships(i).range, 'ro', 'MarkerSize', 12);
    end
    for i = 1:numel(ships)
        s = ships(i);
        ax = nexttile(t);
        b = rangeAxis > s.range - 12 & rangeAxis < s.range + 12;
        plot(ax, rangeAxis(b), 10*log10(double(P(s.spoke, b))), 'k-', 'LineWidth', 1); hold(ax, 'on');
        yline(ax, 10*log10(s.Pexp), 'b--', sprintf('radar eq. %.1f dBW', 10*log10(s.Pexp)), 'LabelHorizontalAlignment', 'left');
        if opt.noise
            yline(ax, 10*log10(noiseBinW), 'r:', 'kT_0 noise / bin', 'LabelHorizontalAlignment', 'left');
        end
        xline(ax, norm(s.pos - [0 0 opt.radarHeight]), 'g:');
        grid(ax, 'on'); xlabel(ax, 'range [m]'); ylabel(ax, 'power [dBW]');
        yl = ylim(ax); yl = [max(yl(1), 10*log10(s.Pexp) - 70), 10*log10(s.Pexp) + 8];
        ylim(ax, yl);
        yyaxis(ax, 'right'); ylim(ax, (yl - dbOffset) / dbPerCount); ylabel(ax, 'counts');
        ax.YAxis(2).Color = [0.4 0.4 0.4];
        title(ax, sprintf('%s, spoke %.1f°: sim %.1f vs eq %.1f dBW', s.label, mech(s.spoke), ...
            10*log10(s.Psim), 10*log10(s.Pexp)), 'FontSize', 9);
    end
    exportgraphics(f, file, 'Resolution', 130);
    if batchStartupOptionUsed, close(f); end
end
