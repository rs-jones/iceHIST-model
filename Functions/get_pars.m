%
% sample_data = get_pars(sample_data,scaling_model,max_depth)
% sample_data = get_pars(sample_data,scaling_model,max_depth,production_rates)
%
% Initialises the CRONUScalc-style physical constants, sample parameters,
% scaling factors and depth-dependent production profiles required by the
% iceHIST forward model.
%
% Inputs:
%   sample_data       Structure produced by get_data.m, with sample metadata
%                     and measured 10Be, 14C and/or 26Al concentrations.
%
%   scaling_model     Production-rate scaling model. Accepted user-facing
%                     options include 'LM', 'LSD'/'SF', 'LSDn'/'SA'. 
%                     The aliases 'LSD' and 'LSDn' are translated 
%                     internally to CRONUScalc notation 'SF' and 'SA', 
%                     respectively.
%
%   max_depth         Maximum mass depth to compute production profiles
%                     to, in g cm^-2.
%
%   production_rates  Optional structure for overriding default production
%                     and decay parameters. This can be used to supply
%                     project-specific or laboratory-specific calibrations,
%                     especially for in situ 14C.
%
% Outputs added to sample_data:
%   pp                Physical constants and production parameters.
%   sp                Sample parameters.
%   sf                Scaling factors.
%   cp                Computed depth-dependent production parameters.
%   production_rates_applied
%                     Record of default and/or user-overridden production
%                     parameters used in the run.
%
% Default production-rate behaviour:
%   physpars(scaling_model) first initialises the CRONUScalc parameter
%   structure. get_pars.m then applies iceHIST defaults for decay constants,
%   spallogenic reference production rates and Balco (2017) Model 1A muon
%   parameters. Spallogenic reference production rates are paired with the
%   selected scaling model where available. Muon production is calculated
%   separately as a function of mass depth and atmospheric pressure by
%   P_mu_total_alpha1.m, and is not recalculated using the selected
%   spallogenic scaling framework.
%
% Notes:
%   iceHIST currently supports in situ 10Be, 14C and 26Al. Other CRONUScalc
%   nuclides are not implemented in the iceHIST forward-model workflows.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
%
% Part of the iceHIST model suite, which is built on versions of iceTEA,
% CRONUS-Earth and CRONUScalc code, with updated muon-production routines
% and production-parameter handling as documented in the iceHIST paper.
%
%
%%

function sample_data = get_pars(sample_data,scaling_model,max_depth,production_rates)

  warning('off','MATLAB:quad:ImproperFcnValue');

  % Optional user-specified production-rate overrides. This allows site-
  % specific, lab-specific or project-specific production rates to be used
  % instead of the default CRONUScalc/global calibration constants set below.
  if nargin < 4
      production_rates = [];
  end


  disp('Generating nuclide parameters...');

  if isstring(scaling_model)
      scaling_model = char(scaling_model);
  end

  if strcmpi(scaling_model,'LSD')
      scaling = 'SF';
  elseif strcmpi(scaling_model,'LSDn')
      scaling = 'SA';
  elseif strcmpi(scaling_model,'Lm')
      scaling = 'LM';
  else
      scaling = scaling_model;
  end
  if nargin < 3 || isempty(max_depth)
      maxdepth_gcm2 = 2500; % Specifies the maximum depth (in g/cm^2) for which production rates will be computed
  else
      maxdepth_gcm2 = max_depth;
  end

  
  % Find number of samples
  n_samples = numel(sample_data.CC.Be10Al26(:,1));

  % Get the physical parameters
  sample_data.pp = physpars(scaling);
  sample_data.pp.scaling_model = scaling;
  

  % -------------------------------------------------------------------------
  % iceHIST default decay constants and production parameters
  %
  % physpars(scaling) initialises the CRONUScalc parameter structure. The
  % values below then impose the iceHIST v1.0 defaults used by the forward
  % model. User-specified production_rates are applied after this block.
  %
  % IMPORTANT:
  % - Spallogenic reference production rates must be paired with the selected
  %   spallation scaling framework.
  % - C-14 production is lab/calibration sensitive; users should supply their
  %   own C-14 production-rate calibration where needed.
  % -------------------------------------------------------------------------

  % Decay constants
  sample_data.pp.lambda10Be = -log(0.5)./1.387e6;  % Be-10 half-life = 1.387 Ma; Chmeleff/Korschinek value
  sample_data.pp.lambda14C  = -log(0.5)./5730;     % C-14 half-life = 5730 yr
  sample_data.pp.lambda26Al = 9.83e-07;            % Al-26 decay constant compatible with Nishiizumi standards; half-life approximately 0.705 Ma

  % Fast-muon cross-section parameters for Balco (2017) Model 1A.
  % Units are cm^2. These are used by P_mu_total_alpha1.m.
  sample_data.pp.sigma010 = 2.8000e-31;  % Be-10; Beacon Heights fit, Balco (2017) Model 1A
  sample_data.pp.sigma014 = 2.3684e-30;  % C-14; Heisinger-derived fast-muon value used by Balco (2017), alpha = 1
  sample_data.pp.sigma026 = 3.8900e-30;  % Al-26; Beacon Heights fit, Balco (2017) Model 1A

  % Effective negative-muon capture yields for Balco (2017) Model 1A.
  % Units are atoms produced per stopped negative muon. These are used by
  % P_mu_total_alpha1.m as P_neg = R .* k_neg.
  sample_data.pp.k_neg10 = 0.00191 .* 0.704 .* 0.1828;  % Be-10; Beacon Heights fit, Balco (2017)
  sample_data.pp.k_neg14 = 0.116   .* 0.704 .* 0.1828;  % C-14; Leymon High fit, Balco (2017)
  sample_data.pp.k_neg26 = 0.0133  .* 0.296 .* 0.6559;  % Al-26; Beacon Heights fit, Balco (2017)

  % Scaling-specific reference spallogenic production rates.
  % Units are atoms g^-1 yr^-1 in quartz at the relevant reference condition.
  % Values follow Borchers et al. (2016), Table 7.
  switch upper(scaling)

      case 'ST'   % Stone (2000) / Lal-Stone scaling
          sample_data.pp.PsBe = 4.01;              % Be-10; Borchers et al. (2016), Table 7
          sample_data.pp.PsAl = 27.93;             % Al-26; Borchers et al. (2016), Table 7
          sample_data.pp.PsC  = 12.24;              % C-14; Borchers et al. (2016) / Hippe (2017) St-equivalent value
          sample_data.pp.sigmaPsBe = 0.32;
          sample_data.pp.sigmaPsAl = 2.7;
          sample_data.pp.sigmaPsC  = sample_data.pp.PsC .* 0.073;
          sample_data.pp.production_rate_default_source = 'ST: Borchers2016 Table 7; C14 uncertainty 7.3 percent';

      case 'LM'   % Time-dependent Lal/Stone scaling
          sample_data.pp.PsBe = 4.00;               % Borchers et al. (2016), Table 7
          sample_data.pp.PsAl = 27.93;              % Borchers et al. (2016), Table 7
          sample_data.pp.PsC  = 12.22;              % Borchers et al. (2016), Table 7
          sample_data.pp.sigmaPsBe = 0.32;          % CRONUScalc stored uncertainty field
          sample_data.pp.sigmaPsAl = 2.7;           % CRONUScalc stored uncertainty field
          sample_data.pp.sigmaPsC  = sample_data.pp.PsC .* 0.073;
          sample_data.pp.production_rate_default_source = 'LM: Borchers2016 Table 7; C14 uncertainty 7.3 percent';

      case 'SF'   % LSD / Sf scaling
          sample_data.pp.PsBe = 4.09;               % Borchers et al. (2016), Table 7
          sample_data.pp.PsAl = 28.61;              % Borchers et al. (2016), Table 7
          sample_data.pp.PsC  = 12.72;              % Borchers et al. (2016), Table 7
          sample_data.pp.sigmaPsBe = 0.35;          % CRONUScalc stored uncertainty field
          sample_data.pp.sigmaPsAl = 3.3;           % CRONUScalc stored uncertainty field
          sample_data.pp.sigmaPsC  = sample_data.pp.PsC .* 0.073;
          sample_data.pp.production_rate_default_source = 'SF/LSD: Borchers2016 Table 7; C14 uncertainty 7.3 percent';

      case 'SA'   % LSDn / Sa scaling
          sample_data.pp.PsBe = 3.92;               % Borchers et al. (2016), Table 7
          sample_data.pp.PsAl = 28.54;              % Borchers et al. (2016), Table 7
          sample_data.pp.PsC  = 12.76;              % Borchers et al. (2016), Table 7
          sample_data.pp.sigmaPsBe = 0.31;          % CRONUScalc stored uncertainty field
          sample_data.pp.sigmaPsAl = 3.1;           % CRONUScalc stored uncertainty field
          sample_data.pp.sigmaPsC  = sample_data.pp.PsC .* 0.073;
          sample_data.pp.production_rate_default_source = 'SA/LSDn: Borchers2016 Table 7; C14 uncertainty 7.3 percent';

      otherwise
          % For other CRONUScalc scaling frameworks, retain physpars(scaling)
          % spallogenic reference production rates. Decay constants and muon
          % parameters above still use the iceHIST defaults.
          sample_data.pp.production_rate_default_source = ['CRONUScalc physpars(' scaling ') with iceHIST decay and muon defaults'];

  end


  % Apply optional user-specified production-rate constants after the model
  % defaults have been set and before computed production parameters are
  % generated. See apply_production_rate_overrides.m for accepted field names.
  sample_data.pp = apply_production_rate_overrides(sample_data.pp,production_rates);

  % Store both the user input and the actual values applied to pp. This makes
  % production-rate override tests and saved-output provenance easier to check.
  sample_data.production_rates = production_rates;
  sample_data.production_rates_applied.PsBe = sample_data.pp.PsBe;
  sample_data.production_rates_applied.PsC = sample_data.pp.PsC;
  sample_data.production_rates_applied.PsAl = sample_data.pp.PsAl;
  sample_data.production_rates_applied.sigmaPsBe = sample_data.pp.sigmaPsBe;
  sample_data.production_rates_applied.sigmaPsC = sample_data.pp.sigmaPsC;
  sample_data.production_rates_applied.sigmaPsAl = sample_data.pp.sigmaPsAl;
  sample_data.production_rates_applied.source = sample_data.pp.production_rate_source;
  sample_data.production_rates_applied.user_overridden = sample_data.pp.production_rates_user_overridden;
  sample_data.production_rates_applied.default_source = sample_data.pp.production_rate_default_source;
  sample_data.production_rates_applied.scaling_model = sample_data.pp.scaling_model;
  
  % Get sample-specific parameters
  for s = 1:n_samples

      % Extract the sample parameters from a sample_data vector
      sample_data.sp1026{s} = samppars1026(sample_data.CC.Be10Al26(s,:));
      if isfield(sample_data.CC,'C14')
          sample_data.sp14{s} = samppars14(sample_data.CC.C14(s,:));
      end

      % Get the scale factors
      sample_data.sf1026{s} = scalefacs1026(sample_data.sp1026{s},scaling);
      if isfield(sample_data.CC,'C14')
          sample_data.sf14{s} = scalefacs14(sample_data.sp14{s},scaling);
      end

      % Computed parameters
      sample_data.cp1026{s} = comppars1026_mod(sample_data.pp,sample_data.sp1026{s},sample_data.sf1026{s},maxdepth_gcm2); % MODIFIED to use Balco's muon model
      if isfield(sample_data.CC,'C14')
          sample_data.cp14{s} = comppars14_mod(sample_data.pp,sample_data.sp14{s},sample_data.sf14{s},maxdepth_gcm2); % MODIFIED to use Balco's muon model
      end

      % Go ahead and produce contemporary scaling factors
      sample_data.sf1026{s}.currentsf = getcurrentsf(sample_data.sf1026{s},0,scaling,'albe');
      if isfield(sample_data.CC,'C14')
          sample_data.sf14{s}.currentsf = getcurrentsf(sample_data.sf14{s},0,scaling,'c');
      end

  end
  
  % Append scaling model
  sample_data.scaling_model = scaling;
  
  % Check given scaling models are consistent
  if ~strcmpi(scaling,sample_data.scaling_model)
      warning('specified scaling model is not the same as that given in the input data.')
  end

  disp('done.');
      
end
