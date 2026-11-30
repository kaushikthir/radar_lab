% Step 0: tool check. Run: matlab -batch "run('step0_tools.m')"
ver
disp('--- which rcs -all'); which rcs -all
disp('--- which rcsdisc'); which rcsdisc -all
disp('--- which platform'); which platform -all
try, g = gpuDevice; fprintf('GPU: %s\n', g.Name); catch e, fprintf('GPU: none (%s)\n', e.message); end
fprintf('cores: %d\n', feature('numcores'));
