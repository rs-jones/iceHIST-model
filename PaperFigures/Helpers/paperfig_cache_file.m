
function data_file = paperfig_cache_file(paths, figure_name, run_mode)

data_file = fullfile(paths.cache_dir, [figure_name '_' lower(char(run_mode)) '_data.mat']);

end
