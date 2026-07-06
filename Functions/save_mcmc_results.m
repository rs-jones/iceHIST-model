%
% save_info = save_mcmc_results(MCMC_results,save_name)
% save_info = save_mcmc_results(MCMC_results,save_name,results_dir)
%
% Saves MCMC results to a .mat file. This helper is separate from the random
% MC save helpers because the output structure is different.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function save_info = save_mcmc_results(MCMC_results,save_name,results_dir)

  if nargin < 2 || isempty(save_name)
      save_name = 'MCMC_results';
  end

  if nargin < 3 || isempty(results_dir)
      results_dir = 'Results';
  end

  if ~exist(results_dir,'dir')
      [made_dir,msg] = mkdir(results_dir);
      if ~made_dir
          error(['Could not create output directory: ' results_dir '. ' msg]);
      end
  end

  timestamp = datestr(now,'yyyymmdd_HHMMSS');
  clean_name = regexprep(save_name,'[^A-Za-z0-9_\-]','_');
  filename = [clean_name '_' timestamp '.mat'];
  filepath = fullfile(results_dir,filename);

  save_info = struct();
  save_info.filename = filename;
  save_info.filepath = filepath;
  save_info.results_dir = results_dir;
  save_info.created = datestr(now);
  save_info.model_family = MCMC_results.model_family;
  save_info.data_type = MCMC_results.data_type;
  save_info.sampling_method = 'mcmc';

  save(filepath,'MCMC_results','save_info','-v7.3');

  disp(['Saved MCMC results to ' filepath])

end
