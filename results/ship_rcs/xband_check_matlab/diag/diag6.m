% Fixed-mesh plate error vs triangle size, both faces (normal +x faces az 0).
d = fileparts(mfilename('fullpath'));
f = 9.41e9; lam = physconst('LightSpeed')/f; a = 0.5; ex = 10*log10(4*pi*a^4/lam^2);
for m = [1 2 4 8]
    p = platform(FileName=fullfile(d, sprintf('plate_edge%dlam.stl', m)), Units='m', UseFileAsMesh=true);
    s = rcs(p, f, [0 180], 0, Solver="PO", Polarization="HH", Scale="linear");
    fprintf('edge <= %d lambda: normal side %+.2f dB, back side %+.2f dB\n', m, 10*log10(s)-ex);
end
