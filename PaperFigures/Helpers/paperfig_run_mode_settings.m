
function settings = paperfig_run_mode_settings(run_mode)

if nargin < 1 || isempty(run_mode)
    run_mode = 'publication';
end

settings = struct();
settings.run_mode = lower(char(run_mode));
settings.export_resolution = 300;
settings.font_size = 10;
settings.label_font_size = 11;
settings.legend_font_size = 9;

switch settings.run_mode
    case 'quick'
        settings.MC_iterations = 10;
        settings.MC_iterations_per_case = 10;
        settings.MCMC_steps = 100;
        settings.MCMC_chains = 2;
        settings.MCMC_burnin = 20;
    case 'publication'
        settings.MC_iterations = 250;
        settings.MC_iterations_per_case = 250;
        settings.MCMC_steps = 1500;
        settings.MCMC_chains = 3;
        settings.MCMC_burnin = 300;
    otherwise
        error('run_mode must be ''quick'' or ''publication''.');
end

end
