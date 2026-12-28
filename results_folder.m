function f = results_folder()
% RESULTS_FOLDER  Folder in which all programs store their results.
f = fullfile(fileparts(mfilename('fullpath')),'..','results'); if ~exist(f,'dir'), mkdir(f); end
end
