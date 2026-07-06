
function paperfig_export(fig, basepath, settings)

try
    exportgraphics(fig, [basepath '.png'], 'Resolution', settings.export_resolution);
    exportgraphics(fig, [basepath '.pdf'], 'ContentType', 'vector');
catch
    warning('exportgraphics failed; falling back to print().');
    print(fig, [basepath '.png'], '-dpng', ['-r' num2str(settings.export_resolution)]);
    print(fig, [basepath '.pdf'], '-dpdf', '-painters');
end

end
