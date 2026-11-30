% Reference RCS (Radar Toolbox) for the canonical shapes, 76.5 GHz.
% Radar looks horizontally; psi = horizontal angle between the shape's
% front (bow) and the line of sight. Writes matlab_reference.csv.
c = physconst('LightSpeed'); fc = 76.5e9;
a_s = 0.25; r_d = 0.25; r_c = 0.1; h_c = 0.5;

% Orientation probes: which (az, el) is face-on / broadside?
fprintf('disc  az0 el0 %.4g | az0 el90 %.4g | az90 el0 %.4g\n', ...
    rcsdisc(r_d,c,fc,0,0), rcsdisc(r_d,c,fc,0,90), rcsdisc(r_d,c,fc,90,0));
fprintf('cyl   az0 el0 %.4g | az0 el90 %.4g | az90 el0 %.4g\n', ...
    rcscylinder(r_c,r_c,h_c,c,fc,0,0), rcscylinder(r_c,r_c,h_c,c,fc,0,90), ...
    rcscylinder(r_c,r_c,h_c,c,fc,90,0));
fprintf('sphere %.4g (pi a^2 = %.4g)\n', rcssphere(a_s,c,fc,0,0), pi*a_s^2);

psi = 0:0.02:180;
% Disc: normal = z if el = 90 is face-on, else along x.
if rcsdisc(r_d,c,fc,0,90) > rcsdisc(r_d,c,fc,0,0)
    disc = arrayfun(@(p) rcsdisc(r_d,c,fc,0,max(-90,min(90,90-p))), psi);
else
    disc = arrayfun(@(p) rcsdisc(r_d,c,fc,p,0), psi);
end
% Cylinder: vertical in our scene, radar horizontal = broadside at every psi.
if rcscylinder(r_c,r_c,h_c,c,fc,0,0) >= rcscylinder(r_c,r_c,h_c,c,fc,0,90)
    side = rcscylinder(r_c,r_c,h_c,c,fc,0,0);      % axis = z
else
    side = rcscylinder(r_c,r_c,h_c,c,fc,0,90);     % axis along x
end
cyl = side * ones(size(psi));
sph = rcssphere(a_s,c,fc,0,0) * ones(size(psi));
T = table(psi', sph', disc', cyl', 'VariableNames', {'psi_deg','sphere_m2','disc_m2','cylinder_m2'});
writetable(T, fullfile(fileparts(mfilename('fullpath')), 'matlab_reference.csv'));
fprintf('wrote %d rows; disc max %.4g, cylinder %.4g\n', numel(psi), max(disc), side);
