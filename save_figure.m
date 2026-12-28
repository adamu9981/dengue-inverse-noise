function save_figure(fig, name, w, h)
% SAVE_FIGURE  Save a figure as a vector PDF of w x h centimetres in the results folder.
f = fullfile(results_folder(),name);
if exist('exportgraphics','file') || exist('exportgraphics','builtin'), exportgraphics(fig,f,'ContentType','vector');
else, set(fig,'PaperUnits','centimeters','PaperSize',[w h],'PaperPosition',[0 0 w h]); print(fig,f,'-dpdf'); end
end
