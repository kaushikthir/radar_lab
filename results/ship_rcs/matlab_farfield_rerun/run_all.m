function run_all()
% Runs every job in plan_all.txt, one after another, in this MATLAB session.
% One line per job: name pol azStep edge chunk el fGHz
% - skips a job whose CSV already exists; a half-done job resumes from parts/
% - an error (e.g. all-NaN remesh) is logged and the next job starts
% - rcs progress bars are hidden so they don't pop up on the desktop
% Progress: queue.log (one line per start/end) and runs.log (results).
here = fileparts(mfilename('fullpath')); cd(here);
set(0, 'DefaultFigureVisible', 'off');
jobs = strtrim(readlines(fullfile(here, 'plan_all.txt'))); jobs = jobs(jobs ~= "");
note = @(msg) writelines(string(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')) + " [run_all] " + msg, ...
                         fullfile(here, 'queue.log'), WriteMode = 'append');
note(sprintf("start: %d jobs in plan_all.txt", numel(jobs)));
for i = 1:numel(jobs)
    w = split(jobs(i));
    name = char(w(1)); pol = w(2); step = str2double(w(3)); edge = str2double(w(4));
    chunk = str2double(w(5)); el = str2double(w(6)); fGHz = str2double(w(7));
    csv = sprintf('%s_%s_el%g_%gGHz.csv', name, pol, el, fGHz);
    if exist(fullfile(here, csv), 'file')
        note(sprintf("skip %d/%d %s (done)", i, numel(jobs), csv)); continue
    end
    note(sprintf("start %d/%d %s el %g f %g GHz", i, numel(jobs), name, el, fGHz));
    try
        run_ship(name, pol, step, edge, chunk, el, fGHz);
        note(sprintf("end %d/%d %s el %g f %g GHz", i, numel(jobs), name, el, fGHz));
    catch ME
        note(sprintf("ERROR %d/%d %s el %g f %g GHz: %s", i, numel(jobs), name, el, fGHz, ME.message));
    end
end
note("all jobs done");
end
