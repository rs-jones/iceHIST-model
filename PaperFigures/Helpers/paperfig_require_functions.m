
function paperfig_require_functions(function_names)

for ii = 1:numel(function_names)
    if exist(function_names{ii}, 'file') ~= 2
        error(['Required model-suite function not found: ', function_names{ii}]);
    end
end

end
