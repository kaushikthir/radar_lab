% Step 3: rough-mesh (MaxEdgeLength 2 lambda) feasibility for ships 2-4:
% triangle count, mesh time, and rcs time for 10 angles. Writes feasibility.log.
here = fileparts(mfilename('fullpath')); f = 9.41e9; lam = physconst('LightSpeed')/f; edge = 2*lam;
fid = fopen(fullfile(here, 'feasibility.log'), 'a');
for name = ["ship2_commando_45m", "ship3_fremm_103m", "ship4_fremm_142m"]
    try
        p = platform; p.FileName = fullfile(here, name + ".stl"); p.Units = 'm';
        t0 = tic; m = mesh(p, MaxEdgeLength = edge, MinEdgeLength = edge/4); tM = toc(t0);
        t1 = tic; s = rcs(p, f, 0:36:324, 0.5, Solver = "PO", Polarization = "HH", Scale = "linear", UseGPU = "auto"); tR = toc(t1);
        msg = sprintf('%s edge %.4f: %d triangles, mesh %.0f s, 10 angles %.0f s -> 360 angles ~%.0f min, 3600 ~%.1f h, NaN %d\n', ...
            name, edge, m.NumTriangles, tM, tR, tR*36/60, tR*360/3600, nnz(isnan(s)));
    catch e
        msg = sprintf('%s edge %.4f: FAILED: %s\n', name, edge, e.message);
    end
    fprintf('%s', msg); fprintf(fid, '%s', msg);
end
fclose(fid);
