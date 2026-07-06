
function paperfig_apply_graphics_defaults(settings)

set(groot, 'DefaultAxesFontSize', settings.font_size);
set(groot, 'DefaultLegendFontSize', settings.legend_font_size);
set(groot, 'DefaultTextFontSize', settings.font_size);
set(groot, 'DefaultAxesLabelFontSizeMultiplier', 1);
set(groot, 'DefaultAxesTitleFontSizeMultiplier', 1);
set(groot, 'DefaultLineLineWidth', 1.2);

end
