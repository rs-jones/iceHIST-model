%
% predN = forward_model_ztCover_101426(exposed_or_not,data,cover)
% predN = forward_model_ztCover_101426(exposed_or_not,data,cover,ee)
% predN = forward_model_ztCover_101426(exposed_or_not,data,cover,ee,options)
%
% Calculates predicted nuclide concentrations for each sample and nuclide
% by integrating over time and depth. Includes time-varying burial.
%
% It uses generated time intervals of exposure/burial (exposed_or_not).
%
% data is a required struct, created using get_data.m.
%
% cover is a struct containing surface cover depth (cover.z_cm) and 
% density (cover.density). Default is zero cover.
%
% ee is an optional struct of erosion rates, for periods of exposure
% (ee.e_expo) and burial (ee.e_bur). Defaults are zero.
%
% IMPORTANT: ee.e_expo and ee.e_bur must be supplied in g cm^-2 yr^-1.
% If user-facing erosion inputs are in mm/ka, convert them before this
% function is called.
%
% options is an optional struct. Current recognised fields are:
%   options.use_full_intervals       - true/false; use the full model
%                                      interval arrays rather than the
%                                      reduced exposure/burial intervals.
%   options.time_dependent_scaling   - true/false; update CRONUScalc
%                                      currentsf values at each interval
%                                      midpoint.
%
% Output is a struct of predicted exposure ages for all time 
% intervals and summed intervals, and then for each nuclide.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function predN = forward_model_ztCover_101426(exposed_or_not,data,cover,ee,options)

  % Suppress warnings
  warning('off','MATLAB:integral2:funVectorization');

  % Check inputs
  if (nargin < 2 || nargin > 5)
      error('forward_model_ztCover_101426 has wrong number of inputs!');
  end

  % If cover is missing, assume no cover
  if (nargin < 3) || isempty(cover)
      cover.z_cm = 0;
      cover.density = 0;
  end

  % If ee is missing, set erosion rates during exposure and burial to zero
  if (nargin < 4) || isempty(ee)
      ee.e_expo = 0; % Erosion rate during exposure
      ee.e_bur = 0;  % Erosion rate during burial
  end
  if ~isfield(ee,'e_expo') || isempty(ee.e_expo)
      ee.e_expo = 0; % Erosion rate during exposure
  end
  if ~isfield(ee,'e_bur') || isempty(ee.e_bur)
      ee.e_bur = 0;  % Erosion rate during burial
  end

  % If options are missing, use default behaviour
  if (nargin < 5) || isempty(options)
      options = struct();
  end
  if ~isfield(options,'use_full_intervals') || isempty(options.use_full_intervals)
      options.use_full_intervals = false;
  end
  if ~isfield(options,'time_dependent_scaling') || isempty(options.time_dependent_scaling)
      options.time_dependent_scaling = false;
  end

  % Optional inherited / initial nuclide inventories. Units are atoms g^-1.
  % If supplied, these are treated as concentrations present at the model
  % start time and decayed to the present before being added to predicted
  % concentrations.
  if ~isfield(options,'inheritance10') || isempty(options.inheritance10)
      options.inheritance10 = 0;
  end
  if ~isfield(options,'inheritance14') || isempty(options.inheritance14)
      options.inheritance14 = 0;
  end
  if ~isfield(options,'inheritance26') || isempty(options.inheritance26)
      options.inheritance26 = 0;
  end

  % Do calculations at model interval resolution if required
  % (e.g. for time-dependent scaling, time-dependent cover, or
  % time-dependent erosion-rate histories). The full arrays contain time
  % nodes, so the final present-day node is dropped here.
  if options.use_full_intervals
      interval_time = exposed_or_not.interval_time(1:end-1);
      exp_logical = exposed_or_not.logical(1:end-1);
      timeBP = exposed_or_not.time(1:end-1);
  else % Otherwise, use reduced intervals for faster computation
      interval_time = exposed_or_not.reduced_interval_time;
      exp_logical = exposed_or_not.reduced_logical;
      timeBP = exposed_or_not.reduced_time;
  end

  % Calculate mass depth of cover above rock sample surface
  if isscalar(cover.z_cm)
      z_cm = cover.z_cm .* ones(size(interval_time)); % Constant cover depth
  else
      z_cm = cover.z_cm(:)'; % Time-varying cover depth
  end

  if isscalar(cover.density)
      cover_density = cover.density .* ones(size(interval_time)); % Constant cover density
  else
      cover_density = cover.density(:)'; % Time-varying cover density
  end

  % Check that cover arrays match the selected interval representation
  if numel(z_cm) ~= numel(interval_time)
      error('cover.z_cm length does not match selected interval_time length.');
  end
  if numel(cover_density) ~= numel(interval_time)
      error('cover.density length does not match selected interval_time length.');
  end

  mass_depth_cover = cover_density .* z_cm; % Convert cover depth to g cm^-2
  mass_depth_cover = max(0, mass_depth_cover); % Ensure no negatives

  % ----------------------------------------------------------------------
  % Cumulative erosion accounting
  % ----------------------------------------------------------------------
  % The model calculates production for the rock that survives to be sampled
  % at the present day. For each past interval, the present-day sample must
  % be shifted downwards by the total rock mass removed after that interval.
  % This total can include subaerial erosion during later exposed intervals
  % and subglacial erosion during later buried intervals.

  % ee.e_expo and ee.e_bur must be in g cm^-2 yr^-1 at this point.
  ero_rate = zeros(size(interval_time));
  ero_rate(logical(exp_logical))  = ee.e_expo; % Subaerial erosion during exposed intervals
  ero_rate(~logical(exp_logical)) = ee.e_bur;  % Subglacial erosion during buried intervals
  ero_rate(interval_time == 0) = 0;            % No erosion during appended zero-duration interval

  % Rock mass removed during each interval
  ero_removed = ero_rate .* interval_time;

  % Cumulative rock mass removed after the end of each interval, by all
  % younger intervals. This is the palaeo-depth correction applied to the
  % present-day sample geometry before production is calculated for interval a.
  cum_ero_after = zeros(size(interval_time));
  for aa = 1:numel(interval_time)-1
      cum_ero_after(aa) = sum(ero_removed(aa+1:end));
  end

  % Midpoint time of each interval, used if time-dependent scaling is enabled
  timeBP_mid = max(0, timeBP - interval_time ./ 2);


  n_intervals = numel(exp_logical);
  n_samples = nnz(~cellfun(@isempty, data));

  N_10 = zeros(n_intervals,n_samples); % Row for each time interval, column for each sample
  N_14 = N_10; N_26 = N_10;  

  % Calculate for each interval
  for a = 1:n_intervals

      % Exposure interval
      if exp_logical(a) == 1

          for b = 1:n_samples

              % Use subaerial erosion rate within this exposure interval
              this_e_rate = ero_rate(a);

              if data{b}.nuclide10 == 1

                  % Compute depths at the end of this exposure period.
                  % Use 10Be-specific geometry where available so that
                  % combined 10Be samples can differ from 14C or 26Al pieces.
                  [base_top_z, base_bottom_z, this_weight] = get_nuclide_geometry(data{b},10);
                  this_top_z = base_top_z + cum_ero_after(a) + mass_depth_cover(a);
                  this_bottom_z = base_bottom_z + cum_ero_after(a) + mass_depth_cover(a);

                  % Define production rate functions
                  l = data{b}.pp.lambda10Be;
                  sf10_this = get_interval_sf(data{b}.sf10{1},data{b}.pp,timeBP_mid(a),10,options);
                  pr_func = @(z,t) PR_Z((z + this_e_rate.*t),data{b}.pp,sf10_this,data{b}.cp10{1},10) .* exp(-l.*t);

                  % Integrate over time and depth for each sample
                  Integrated_N = zeros(size(this_top_z));
                  for c = 1:length(this_top_z)
                      % Integrate each sample from top depth to bottom depth and from zero to the exposure time in this time step.
                      % Divide integral by sample thickness.
                      Integrated_N(c) = integral2(pr_func,this_top_z(c),this_bottom_z(c),0,interval_time(a),...
                          'Method','iterated', 'RelTol',1e-6,'AbsTol',1e-6) ./ (this_bottom_z(c) - this_top_z(c));
                  end

                  % Average by mineral weight (only necessary if multiple weights for a sample)
                  this_N_10 = ( (sum(Integrated_N.*this_weight))./sum(this_weight) );

                  % Account for decay from end of interval to present 
                  % (only if there are more than one total interval + 0)
                  if (n_intervals > 2) && (a < n_intervals)
                      timeBP_intervalEnd = timeBP(a) - interval_time(a);
                      N_10(a,b) = this_N_10 .* exp(-l .* timeBP_intervalEnd);
                  else
                      N_10(a,b) = this_N_10;
                  end

              end

              if data{b}.nuclide14 == 1

                  % Compute depths at the end of this exposure period.
                  % Use 14C-specific geometry where available so that
                  % combined 14C samples can differ from 10Be or 26Al pieces.
                  [base_top_z, base_bottom_z, this_weight] = get_nuclide_geometry(data{b},14);
                  this_top_z = base_top_z + cum_ero_after(a) + mass_depth_cover(a);
                  this_bottom_z = base_bottom_z + cum_ero_after(a) + mass_depth_cover(a);

                  % Define production rate functions
                  l = data{b}.pp.lambda14C;
                  sf14_this = get_interval_sf(data{b}.sf14{1},data{b}.pp,timeBP_mid(a),14,options);
                  pr_func = @(z,t) PR_Z((z + this_e_rate.*t),data{b}.pp,sf14_this,data{b}.cp14{1},14) .* exp(-l.*t);

                  % Integrate over time and depth for each sample
                  Integrated_N = zeros(size(this_top_z));
                  for c = 1:length(this_top_z)
                      % Integrate each sample from top depth to bottom depth and from zero to the exposure time in this time step.
                      % Divide integral by sample thickness.
                      Integrated_N(c) = integral2(pr_func,this_top_z(c),this_bottom_z(c),0,interval_time(a),...
                          'Method','iterated', 'RelTol',1e-6,'AbsTol',1e-6) ./ (this_bottom_z(c) - this_top_z(c));
                  end

                  % Average by mineral weight (only necessary if multiple weights for a sample)
                  this_N_14 = ( (sum(Integrated_N.*this_weight))./sum(this_weight) );

                  % Account for decay from end of interval to present 
                  % (only if there are more than one total interval + 0)
                  if (n_intervals > 2) && (a < n_intervals)
                      timeBP_intervalEnd = timeBP(a) - interval_time(a);
                      N_14(a,b) = this_N_14 .* exp(-l .* timeBP_intervalEnd);
                  else
                      N_14(a,b) = this_N_14;
                  end

              end

              if data{b}.nuclide26 == 1

                  % Compute depths at the end of this exposure period.
                  % Use 26Al-specific geometry where available so that
                  % combined 26Al samples can differ from 10Be or 14C pieces.
                  [base_top_z, base_bottom_z, this_weight] = get_nuclide_geometry(data{b},26);
                  this_top_z = base_top_z + cum_ero_after(a) + mass_depth_cover(a);
                  this_bottom_z = base_bottom_z + cum_ero_after(a) + mass_depth_cover(a);

                  % Define production rate functions
                  l = data{b}.pp.lambda26Al;
                  sf26_this = get_interval_sf(data{b}.sf26{1},data{b}.pp,timeBP_mid(a),26,options);
                  pr_func = @(z,t) PR_Z((z + this_e_rate.*t),data{b}.pp,sf26_this,data{b}.cp26{1},26) .* exp(-l.*t);

                  % Integrate over time and depth for each sample
                  Integrated_N = zeros(size(this_top_z));
                  for c = 1:length(this_top_z)
                      % Integrate each sample from top depth to bottom depth and from zero to the exposure time in this time step.
                      % Divide integral by sample thickness.
                      Integrated_N(c) = integral2(pr_func,this_top_z(c),this_bottom_z(c),0,interval_time(a),...
                          'Method','iterated', 'RelTol',1e-6,'AbsTol',1e-6) ./ (this_bottom_z(c) - this_top_z(c));
                  end

                  % Average by mineral weight (only necessary if multiple weights for a sample)
                  this_N_26 = ( (sum(Integrated_N.*this_weight))./sum(this_weight) );

                  % Account for decay from end of interval to present 
                  % (only if there are more than one total interval + 0)
                  if (n_intervals > 2) && (a < n_intervals)
                      timeBP_intervalEnd = timeBP(a) - interval_time(a);
                      N_26(a,b) = this_N_26 .* exp(-l .* timeBP_intervalEnd);
                  else
                      N_26(a,b) = this_N_26;
                  end

              end

              clear Integrated_N;              
          end


      % Burial interval
      else

          for b = 1:n_samples

              % Use subglacial erosion rate within this burial interval
              this_e_rate = ero_rate(a);

              if data{b}.nuclide10 == 1

                  % Compute depths at the end of this burial period.
                  % Account for ice cover, cumulative later erosion, and
                  % 10Be-specific geometry where available.
                  [base_top_z, base_bottom_z, this_weight] = get_nuclide_geometry(data{b},10);
                  this_top_z = base_top_z + cum_ero_after(a) + mass_depth_cover(a);
                  this_bottom_z = base_bottom_z + cum_ero_after(a) + mass_depth_cover(a);

                  % Define production rate functions
                  l = data{b}.pp.lambda10Be;
                  sf10_this = get_interval_sf(data{b}.sf10{1},data{b}.pp,timeBP_mid(a),10,options);
                  pr_func = @(z,t) PR_Z((z + this_e_rate.*t),data{b}.pp,sf10_this,data{b}.cp10{1},10) .* exp(-l.*t);

                  % Integrate over time and depth for each sample
                  Integrated_N = zeros(size(this_top_z));
                  for c = 1:length(this_top_z)
                      % Integrate each sample from top depth to bottom depth and from zero to the exposure time in this time step.
                      % Divide integral by sample thickness.
                      Integrated_N(c) = integral2(pr_func,this_top_z(c),this_bottom_z(c),0,interval_time(a),...
                          'Method','iterated', 'RelTol',1e-6,'AbsTol',1e-6) ./ (this_bottom_z(c) - this_top_z(c));
                  end

                  % Average by mineral weight (only necessary if multiple weights for a sample)
                  this_N_10 = ( (sum(Integrated_N.*this_weight))./sum(this_weight) );

                  % Account for decay from end of interval to present 
                  % (only if there are more than one total interval + 0)
                  if (n_intervals > 2) && (a < n_intervals)
                      timeBP_intervalEnd = timeBP(a) - interval_time(a);
                      N_10(a,b) = this_N_10 .* exp(-l .* timeBP_intervalEnd);
                  else
                      N_10(a,b) = this_N_10;
                  end
              end

              if data{b}.nuclide14 == 1

                  % Compute depths at the end of this burial period.
                  % Account for ice cover, cumulative later erosion, and
                  % 14C-specific geometry where available.
                  [base_top_z, base_bottom_z, this_weight] = get_nuclide_geometry(data{b},14);
                  this_top_z = base_top_z + cum_ero_after(a) + mass_depth_cover(a);
                  this_bottom_z = base_bottom_z + cum_ero_after(a) + mass_depth_cover(a);

                  % Define production rate functions
                  l = data{b}.pp.lambda14C;
                  sf14_this = get_interval_sf(data{b}.sf14{1},data{b}.pp,timeBP_mid(a),14,options);
                  pr_func = @(z,t) PR_Z((z + this_e_rate.*t),data{b}.pp,sf14_this,data{b}.cp14{1},14) .* exp(-l.*t);

                  % Integrate over time and depth for each sample
                  Integrated_N = zeros(size(this_top_z));
                  for c = 1:length(this_top_z)
                      % Integrate each sample from top depth to bottom depth and from zero to the exposure time in this time step.
                      % Divide integral by sample thickness.
                      Integrated_N(c) = integral2(pr_func,this_top_z(c),this_bottom_z(c),0,interval_time(a),...
                          'Method','iterated', 'RelTol',1e-6,'AbsTol',1e-6) ./ (this_bottom_z(c) - this_top_z(c));
                  end

                  % Average by mineral weight (only necessary if multiple weights for a sample)
                  this_N_14 = ( (sum(Integrated_N.*this_weight))./sum(this_weight) );

                  % Account for decay from end of interval to present 
                  % (only if there are more than one total interval + 0)
                  if (n_intervals > 2) && (a < n_intervals)
                      timeBP_intervalEnd = timeBP(a) - interval_time(a);
                      N_14(a,b) = this_N_14 .* exp(-l .* timeBP_intervalEnd);
                  else
                      N_14(a,b) = this_N_14;
                  end

              end

              if data{b}.nuclide26 == 1

                  % Compute depths at the end of this burial period.
                  % Account for ice cover, cumulative later erosion, and
                  % 26Al-specific geometry where available.
                  [base_top_z, base_bottom_z, this_weight] = get_nuclide_geometry(data{b},26);
                  this_top_z = base_top_z + cum_ero_after(a) + mass_depth_cover(a);
                  this_bottom_z = base_bottom_z + cum_ero_after(a) + mass_depth_cover(a);

                  % Define production rate functions
                  l = data{b}.pp.lambda26Al;
                  sf26_this = get_interval_sf(data{b}.sf26{1},data{b}.pp,timeBP_mid(a),26,options);
                  pr_func = @(z,t) PR_Z((z + this_e_rate.*t),data{b}.pp,sf26_this,data{b}.cp26{1},26) .* exp(-l.*t);

                  % Integrate over time and depth for each sample
                  Integrated_N = zeros(size(this_top_z));
                  for c = 1:length(this_top_z)
                      % Integrate each sample from top depth to bottom depth and from zero to the exposure time in this time step.
                      % Divide integral by sample thickness.
                      Integrated_N(c) = integral2(pr_func,this_top_z(c),this_bottom_z(c),0,interval_time(a),...
                          'Method','iterated', 'RelTol',1e-6,'AbsTol',1e-6) ./ (this_bottom_z(c) - this_top_z(c));
                  end

                  % Average by mineral weight (only necessary if multiple weights for a sample)
                  this_N_26 = ( (sum(Integrated_N.*this_weight))./sum(this_weight) );

                  % Account for decay from end of interval to present 
                  % (only if there are more than one total interval + 0)
                  if (n_intervals > 2) && (a < n_intervals)
                      timeBP_intervalEnd = timeBP(a) - interval_time(a);
                      N_26(a,b) = this_N_26 .* exp(-l .* timeBP_intervalEnd);
                  else
                      N_26(a,b) = this_N_26;
                  end

              end

              clear Integrated_N;              
          end

      end
  end


  predN.all.N10 = N_10;
  predN.all.N14 = N_14;
  predN.all.N26 = N_26;

  % Sum all intervals
  predN.sum.N10 = sum(N_10);
  predN.sum.N14 = sum(N_14);
  predN.sum.N26 = sum(N_26);

  % Add optional inherited / initial nuclide inventories. These inherited
  % concentrations are assumed to be present at the model start time and are
  % decayed to the present. This is deliberately simple and should be
  % interpreted as an initial inventory / inheritance sensitivity option.
  model_start_time_yr = max(timeBP);
  if options.inheritance10 ~= 0
      inherited10_present = options.inheritance10 .* exp(-data{1}.pp.lambda10Be .* model_start_time_yr);
      measured10 = false(size(predN.sum.N10));
      for bb = 1:n_samples
          measured10(bb) = isfield(data{bb},'nuclide10') && data{bb}.nuclide10 == 1;
      end
      predN.sum.N10(measured10) = predN.sum.N10(measured10) + inherited10_present;
  end
  if options.inheritance14 ~= 0
      inherited14_present = options.inheritance14 .* exp(-data{1}.pp.lambda14C .* model_start_time_yr);
      measured14 = false(size(predN.sum.N14));
      for bb = 1:n_samples
          measured14(bb) = isfield(data{bb},'nuclide14') && data{bb}.nuclide14 == 1;
      end
      predN.sum.N14(measured14) = predN.sum.N14(measured14) + inherited14_present;
  end
  if options.inheritance26 ~= 0
      inherited26_present = options.inheritance26 .* exp(-data{1}.pp.lambda26Al .* model_start_time_yr);
      measured26 = false(size(predN.sum.N26));
      for bb = 1:n_samples
          measured26(bb) = isfield(data{bb},'nuclide26') && data{bb}.nuclide26 == 1;
      end
      predN.sum.N26(measured26) = predN.sum.N26(measured26) + inherited26_present;
  end

  predN.inheritance.N10_model_start = options.inheritance10;
  predN.inheritance.N14_model_start = options.inheritance14;
  predN.inheritance.N26_model_start = options.inheritance26;
  predN.inheritance.model_start_time_yr = model_start_time_yr;

  % Remove zeros (nuclides not measured)
  predN.sum.N10(predN.sum.N10==0) = NaN;
  predN.sum.N14(predN.sum.N14==0) = NaN;
  predN.sum.N26(predN.sum.N26==0) = NaN;

  % Add time, cover depth and erosion diagnostics
  predN.interval_times = interval_time;
  predN.mass_depth_cover = mass_depth_cover;
  predN.timeBP = timeBP;
  predN.timeBP_mid = timeBP_mid;
  predN.erosion_rate_gcm2yr = ero_rate;
  predN.erosion_removed_gcm2 = ero_removed;
  predN.cum_ero_after_gcm2 = cum_ero_after;
  predN.options = options;

end


function sf_out = get_interval_sf(sf_in,pp,timeBP_mid_yr,nuclide,options)

  % Return the existing/current scaling factors unless time-dependent
  % scaling has explicitly been requested.
  sf_out = sf_in;

  if ~isfield(options,'time_dependent_scaling') || ~options.time_dependent_scaling
      return
  end

  % Use the scaling model selected in get_pars.m. For time-dependent models
  % such as SA/LSDn, SF/LSD and Lm/LM, getcurrentsf evaluates the appropriate value at
  % the requested palaeo-time.
  if isfield(pp,'scaling_model')
      scaling_model = pp.scaling_model;
  elseif isfield(options,'scaling_model')
      scaling_model = options.scaling_model;
  else
      error('Scaling model is missing. Store it as pp.scaling_model in get_pars.m.');
  end

  % CRONUScalc getcurrentsf uses ka relative to 2010, with negative values
  % representing the past. timeBP_mid_yr is yr BP.
  t_kyr_cronus = -timeBP_mid_yr ./ 1000;

  % CRONUScalc groups 10Be and 26Al together as "albe", and 14C as "c".
  if nuclide == 10 || nuclide == 26
      nuclide_group = 'albe';
  elseif nuclide == 14
      nuclide_group = 'c';
  else
      error('Unsupported nuclide for time-dependent scaling.');
  end

  sf_out.currentsf = getcurrentsf(sf_out,t_kyr_cronus,scaling_model,nuclide_group);

end


function [top_z,bottom_z,weight] = get_nuclide_geometry(sample,nuclide)

  % Get sample geometry for each nuclide.
  % This allows, for example, pieces A+B to be combined for 10Be while
  % pieces A and B are separate 14C measurements. If nuclide-specific
  % geometry is missing, fall back to the generic geometry used in the
  % original model.

  switch nuclide

      case 10
          if isfield(sample,'top_z_gcm2_10') && isfield(sample,'bottom_z_gcm2_10')
              top_z = sample.top_z_gcm2_10;
              bottom_z = sample.bottom_z_gcm2_10;
          else
              top_z = sample.top_z_gcm2;
              bottom_z = sample.bottom_z_gcm2;
          end

          if isfield(sample,'weight10') && ~isempty(sample.weight10)
              weight = sample.weight10;
          else
              weight = ones(size(top_z));
          end

      case 14
          if isfield(sample,'top_z_gcm2_14') && isfield(sample,'bottom_z_gcm2_14')
              top_z = sample.top_z_gcm2_14;
              bottom_z = sample.bottom_z_gcm2_14;
          else
              top_z = sample.top_z_gcm2;
              bottom_z = sample.bottom_z_gcm2;
          end

          if isfield(sample,'weight14') && ~isempty(sample.weight14)
              weight = sample.weight14;
          else
              weight = ones(size(top_z));
          end

      case 26
          if isfield(sample,'top_z_gcm2_26') && isfield(sample,'bottom_z_gcm2_26')
              top_z = sample.top_z_gcm2_26;
              bottom_z = sample.bottom_z_gcm2_26;
          else
              top_z = sample.top_z_gcm2;
              bottom_z = sample.bottom_z_gcm2;
          end

          if isfield(sample,'weight26') && ~isempty(sample.weight26)
              weight = sample.weight26;
          else
              weight = ones(size(top_z));
          end

      otherwise
          error('Unsupported nuclide.');
  end

  % Work with row vectors so vectorised weighting behaves consistently
  top_z = top_z(:)';
  bottom_z = bottom_z(:)';
  weight = weight(:)';

  if numel(top_z) ~= numel(bottom_z)
      error('Top and bottom geometry vectors have different lengths.');
  end
  if numel(weight) ~= numel(top_z)
      error('Weight and geometry vectors have different lengths.');
  end

end
