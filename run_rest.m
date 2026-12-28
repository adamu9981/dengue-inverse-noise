function run_rest(part)
% RUN_REST  Runs the remaining programs one after another, without supervision.
%   run_rest        Part B: Figure 4, posteriors, forecasts, Figure 5, Bayes factor (run_posterior must be finished)
%   run_rest('C')   Part C: long checks on simulated data and robustness
%   run_rest('BC')  both parts
% Finished steps are remembered in results/finished_steps. If MATLAB stops, type the same command again: it continues
% with the first unfinished step. An error in one step does not stop the others.
% Everything that is printed is also saved in results/my_results.txt.
if nargin < 1, part = 'B'; end
here = fileparts(mfilename('fullpath')); old = cd(here); back = onCleanup(@() cd(old));
addpath(fullfile(here,'core')); out = results_folder(); mark = fullfile(out,'finished_steps'); if ~exist(mark,'dir'), mkdir(mark); end
B = {'fig_thailand','run_posterior(''no_control'')','run_posterior(''constant_traits'')','run_forecast','fig_forecast','run_bayes_factor'};
C = {'run_recovery','run_sirs','run_posterior(''reporting03'')','run_posterior(''infectious9'')','run_recruitment', ...
    'run_bayes_factor(''2025-12-31'')','run_conventional','run_coverage'};
steps = {}; if any(part == 'B'), steps = [steps B]; end, if any(part == 'C'), steps = [steps C]; end
if any(part == 'B') && ~exist(fullfile(out,'posterior_main.mat'),'file'), error('Run run_posterior first and wait until it is finished.'); end
diary(fullfile(out,'my_results.txt')); stop = onCleanup(@() diary('off')); bad = {};
for k = 1:numel(steps)
    f = fullfile(mark,[regexprep(steps{k},'[^A-Za-z0-9]','_') '.txt']);
    if exist(f,'file') && ~strncmp(steps{k},'fig_',4), fprintf('\nAlready finished: %s\n',steps{k}); continue; end
    fprintf('\n===== Step %d of %d: %s   (started %s)\n',k,numel(steps),steps{k},datestr(now)); t = tic;
    try
        one_step(steps{k}); fprintf('===== Finished %s after %.1f minutes\n',steps{k},toc(t)/60); h = fopen(f,'w'); fprintf(h,'%s\n',datestr(now)); fclose(h);
    catch e
        bad{end+1} = steps{k}; fprintf('===== ERROR in %s: %s\n',steps{k},e.message); %#ok<AGROW>
        for j = 1:numel(e.stack), fprintf('      %s, line %d\n',e.stack(j).name,e.stack(j).line); end
    end
end
if isempty(bad), fprintf('\nAll steps are finished.\n'); else, fprintf('\nThese steps had an error:\n'); fprintf('  %s\n',bad{:}); end
fprintf('Please keep the file %s\n',fullfile(out,'my_results.txt'));
end
function one_step(command)
eval(command);                                                             % own workspace, because the figure programs clear their variables
end
