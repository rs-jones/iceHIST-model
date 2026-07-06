
function paths = paperfig_setup(script_file, figure_name)

paper_dir = fileparts(script_file);
if isempty(paper_dir)
    paper_dir = pwd;
end

model_root = fileparts(paper_dir);
paths = struct();
paths.paper_dir = paper_dir;
paths.model_root = model_root;
paths.helper_dir = fullfile(paper_dir, 'Helpers');
paths.output_dir = fullfile(paper_dir, 'Outputs');
paths.cache_dir = fullfile(paths.output_dir, 'Cache');
paths.figure_name = figure_name;

if ~exist(paths.output_dir, 'dir')
    mkdir(paths.output_dir);
end
if ~exist(paths.cache_dir, 'dir')
    mkdir(paths.cache_dir);
end

addpath(paths.helper_dir);

functions_dir = fullfile(model_root, 'Functions');
if exist(functions_dir, 'dir') ~= 7
    error(['Could not find the model-suite Functions folder at: ', functions_dir, newline, ...
        'Place PaperFigures at the same folder level as Functions.']);
end

addpath(model_root);
addpath(genpath(functions_dir));
cd(model_root);

end
