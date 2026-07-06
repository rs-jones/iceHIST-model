%% Function to set up and run model for Figure 03
% Demonstration of the iceHIST model suite.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu

function varargout = paperfig_fig03_helper(action, varargin)

switch lower(char(action))
    case 'required_functions'
        varargout{1} = { 'get_data_101426', 'get_pars', 'prepare_model_data_for_forward', 'periods_core', 'calculate_core_depth_profile', 'prodz1026', 'prodz14' };
    case 'build'
        varargout{1} = build_figure03_data(varargin{:});
    case 'plot'
        varargout{1} = plot_figure03(varargin{:});
    otherwise
        error('Unknown helper action: %s', action);
end

end


function figure_data = build_figure03_data(data_file, settings)

if nargin < 2 || isempty(settings)
    settings = struct();
end

col = struct();
col.be10        = [0.208 0.475 0.694];
col.c14         = [0.860 0.098 0.106];
col.al26        = [0.962 0.479 0.000];
col.baseline    = [0.10 0.10 0.10];
col.exposed     = [0.847 0.371 0.0078];
col.buried      = [0.40 0.66 0.81];
col.burial      = [0.72 0.54 0.08];
col.ice_cover   = [0.25 0.55 0.85];
col.subaerial   = [0.574 0.294 0.615];
col.spall       = [0.35 0.35 0.35];
col.muon        = [0.35 0.35 0.35];

nuclide_names = {'^{10}Be','^{14}C','^{26}Al'};
nuclide_cols = [col.be10; col.c14; col.al26];

axis_font_size = 10;
legend_font_size = 10;

input_name = fullfile('Measured_datasets','exampleCoreData_101426');
scaling_model = 'LSDn';
rock_density = 2.7;
prod_max_depth_m = 1000;
production_rates = [];
model_interval = 1000;
nuclides_to_model = ["10Be","14C","26Al"];

sample_data_raw = get_data_101426(input_name);
sample_data = get_pars(sample_data_raw, scaling_model, ...
    prod_max_depth_m .* 100 .* rock_density, production_rates);
core_data = prepare_model_data_for_forward(sample_data, nuclides_to_model);

sample_data_prod = activate_first_sample_all_nuclides_for_production(sample_data_raw);
sample_data_prod = get_pars(sample_data_prod, scaling_model, ...
    prod_max_depth_m .* 100 .* rock_density, production_rates);
core_data_prod = prepare_model_data_for_forward(sample_data_prod, nuclides_to_model);

model_start_ka = 100;
depth_profile_cm = linspace(0.5, 250, 160);
sample_thickness_cm = 1.0;

base_inputs = base_periods_inputs(rock_density, model_start_ka);

depth_prod_cm = linspace(0, 300, 400);
z_prod_gcm2 = rock_density .* depth_prod_cm;

z_lookup_max_gcm2 = 3000;
z_lookup_gcm2 = linspace(0, z_lookup_max_gcm2, 1200);

prod_profiles = get_model_production_profiles_quiet(core_data_prod, z_lookup_gcm2);

depth_prod_cm = depth_prod_cm(:);
z_prod_gcm2 = z_prod_gcm2(:);

total10 = interp1(prod_profiles.z_gcm2(:), prod_profiles.total10(:), z_prod_gcm2, 'linear', 'extrap');
total14 = interp1(prod_profiles.z_gcm2(:), prod_profiles.total14(:), z_prod_gcm2, 'linear', 'extrap');
total26 = interp1(prod_profiles.z_gcm2(:), prod_profiles.total26(:), z_prod_gcm2, 'linear', 'extrap');
spall10 = interp1(prod_profiles.z_gcm2(:), prod_profiles.spall10(:), z_prod_gcm2, 'linear', 'extrap');
spall14 = interp1(prod_profiles.z_gcm2(:), prod_profiles.spall14(:), z_prod_gcm2, 'linear', 'extrap');
spall26 = interp1(prod_profiles.z_gcm2(:), prod_profiles.spall26(:), z_prod_gcm2, 'linear', 'extrap');
muon10  = interp1(prod_profiles.z_gcm2(:), prod_profiles.muon10(:), z_prod_gcm2, 'linear', 'extrap');
muon14  = interp1(prod_profiles.z_gcm2(:), prod_profiles.muon14(:), z_prod_gcm2, 'linear', 'extrap');
muon26  = interp1(prod_profiles.z_gcm2(:), prod_profiles.muon26(:), z_prod_gcm2, 'linear', 'extrap');

total10(total10 < 0) = 0;
total14(total14 < 0) = 0;
total26(total26 < 0) = 0;
spall10(spall10 < 0) = 0;
spall14(spall14 < 0) = 0;
spall26(spall26 < 0) = 0;
muon10(muon10 < 0) = 0;
muon14(muon14 < 0) = 0;
muon26(muon26 < 0) = 0;

total_rel_be10 = total10 ./ total10(1);
total_rel_c14  = total14 ./ total14(1);
total_rel_al26 = total26 ./ total26(1);

spall_frac_be10 = safe_ratio(spall10, spall10 + muon10);
spall_frac_c14  = safe_ratio(spall14, spall14 + muon14);
spall_frac_al26 = safe_ratio(spall26, spall26 + muon26);

production_check = struct();
production_check.surface_total_production = [total10(1), total14(1), total26(1)];
production_check.relative_al26_be10_shape_range = [ ...
    min(total_rel_al26 ./ total_rel_be10, [], 'omitnan'), ...
    max(total_rel_al26 ./ total_rel_be10, [], 'omitnan')];
production_check.surface_spallogenic_fraction = [ ...
    spall_frac_be10(1), spall_frac_c14(1), spall_frac_al26(1)];
production_check.deep_spallogenic_fraction_depth_cm = depth_prod_cm(end);
production_check.deep_spallogenic_fraction = [ ...
    spall_frac_be10(end), spall_frac_c14(end), spall_frac_al26(end)];

lambda10 = core_data{1}.pp.lambda10Be;
lambda14 = core_data{1}.pp.lambda14C;
lambda26 = core_data{1}.pp.lambda26Al;

time_demo_ka = linspace(model_start_ka, 0, 1601);
simple_history = struct();
simple_history.start_ka = model_start_ka;
simple_history.burial_start_ka = 80;
simple_history.burial_end_ka = 20;
simple_history.description = '100-80 ka exposure, 80-20 ka burial, 20-0 ka exposure';

surface_production = [total10(1); total14(1); total26(1)];
lambda_vec = [lambda10; lambda14; lambda26];

N_time = forward_integrate_simple_history(time_demo_ka, surface_production, lambda_vec, ...
    simple_history.burial_start_ka, simple_history.burial_end_ka);
N_time_norm = bsxfun(@rdivide, N_time, max(N_time, [], 2));

burial_kyr = linspace(0, 75, 500);
burial_remaining = [ ...
    exp(-lambda10 .* burial_kyr .* 1000); ...
    exp(-lambda14 .* burial_kyr .* 1000); ...
    exp(-lambda26 .* burial_kyr .* 1000)];

scenarios = struct();
scenarios.baseline.label = 'Constant exposure';
scenarios.baseline.group = 'baseline';
scenarios.baseline.value = 0;
scenarios.baseline.units = '';
scenarios.baseline.colour = col.baseline;
scenarios.baseline.inputs = make_constant_exposure_inputs(base_inputs, 0, 0);

burial_values_kyr = [25 50 75];
burial_shades = shade_series(col.burial, numel(burial_values_kyr));
burial_names = cell(size(burial_values_kyr));
for ii = 1:numel(burial_values_kyr)
    nm = scenario_field_name('burial', burial_values_kyr(ii), 'kyr');
    burial_names{ii} = nm;
    scenarios.(nm).label = sprintf('Burial %g kyr', burial_values_kyr(ii));
    scenarios.(nm).group = 'burial';
    scenarios.(nm).value = burial_values_kyr(ii);
    scenarios.(nm).units = 'kyr';
    scenarios.(nm).colour = burial_shades(ii,:);
    scenarios.(nm).inputs = make_exposure_then_recent_burial_inputs(base_inputs, burial_values_kyr(ii));
end

ice_cover_values_m = [1 4 10];
ice_shades = shade_series(col.ice_cover, numel(ice_cover_values_m));
ice_names = cell(size(ice_cover_values_m));
for ii = 1:numel(ice_cover_values_m)
    nm = scenario_field_name('ice', ice_cover_values_m(ii), 'm');
    ice_names{ii} = nm;
    scenarios.(nm).label = sprintf('Ice cover %g m', ice_cover_values_m(ii));
    scenarios.(nm).group = 'ice_cover';
    scenarios.(nm).value = ice_cover_values_m(ii);
    scenarios.(nm).units = 'm';
    scenarios.(nm).colour = ice_shades(ii,:);
    scenarios.(nm).inputs = make_constant_exposure_inputs(base_inputs, 0, ice_cover_values_m(ii));
end

subaerial_values_mmka = [0.5 1.5 2.5];
subaerial_shades = shade_series(col.subaerial, numel(subaerial_values_mmka));
subaerial_names = cell(size(subaerial_values_mmka));
for ii = 1:numel(subaerial_values_mmka)
    nm = scenario_field_name('subaerial', subaerial_values_mmka(ii), 'mmka');
    subaerial_names{ii} = nm;
    scenarios.(nm).label = sprintf('Subaerial erosion %g mm kyr^{-1}', subaerial_values_mmka(ii));
    scenarios.(nm).group = 'subaerial';
    scenarios.(nm).value = subaerial_values_mmka(ii);
    scenarios.(nm).units = 'mm kyr^-1';
    scenarios.(nm).colour = subaerial_shades(ii,:);
    scenarios.(nm).inputs = make_constant_exposure_inputs(base_inputs, subaerial_values_mmka(ii), 0);
end

scenario_order_depth = [{'baseline'}, burial_names(:)', ice_names(:)', ...
    subaerial_names(:)'];

for ss = 1:numel(scenario_order_depth)
    nm = scenario_order_depth{ss};
    scenarios.(nm).profile = calculate_core_depth_profile_quiet(core_data, ...
        scenarios.(nm).inputs, model_interval, depth_profile_cm, ...
        'sample_thickness_cm', sample_thickness_cm, ...
        'model_function', @periods_core);
end

surface_scenario_order = {'baseline', burial_names{1}, ice_names{1}, ...
    subaerial_names{2}};
surface_scenario_labels = { ...
    'Constant exposure', ...
    sprintf('Burial %g kyr', burial_values_kyr(1)), ...
    sprintf('Ice cover %g m', ice_cover_values_m(1)), ...
    sprintf('Subaerial erosion %g', subaerial_values_mmka(2))};

surface_N = compute_surface_sensitivity_concentrations(surface_scenario_order, ...
    scenarios, prod_profiles, prod_profiles.z_gcm2, model_start_ka, lambda_vec, ...
    rock_density, base_inputs.density_ice);
relative_N = bsxfun(@rdivide, surface_N, surface_N(1,:));

if all(~isfinite(surface_N(:,3)))
    error('Synthetic 26Al predictions are unavailable for Figure 03.');
end

figure_data = struct();
figure_data.description = 'Figure 03 forward-model concept and process sensitivity.';
figure_data.production_check = production_check;
figure_data.col = col;
figure_data.nuclide_names = nuclide_names;
figure_data.nuclide_cols = nuclide_cols;
figure_data.axis_font_size = axis_font_size;
figure_data.legend_font_size = legend_font_size;
figure_data.input_name = input_name;
figure_data.scaling_model = scaling_model;
figure_data.model_interval = model_interval;
figure_data.model_start_ka = model_start_ka;
figure_data.simple_history = simple_history;
figure_data.time_demo_ka = time_demo_ka;
figure_data.N_time = N_time;
figure_data.N_time_norm = N_time_norm;
figure_data.depth_prod_cm = depth_prod_cm;
figure_data.total_rel_be10 = total_rel_be10;
figure_data.total_rel_c14 = total_rel_c14;
figure_data.total_rel_al26 = total_rel_al26;
figure_data.spall_frac_be10 = spall_frac_be10;
figure_data.spall_frac_c14 = spall_frac_c14;
figure_data.spall_frac_al26 = spall_frac_al26;
figure_data.burial_kyr = burial_kyr;
figure_data.burial_remaining = burial_remaining;
figure_data.surface_scenario_order = surface_scenario_order;
figure_data.surface_scenario_labels = surface_scenario_labels;
figure_data.surface_N = surface_N;
figure_data.relative_N = relative_N;
figure_data.depth_scenario_order = scenario_order_depth;
figure_data.depth_profile_cm = depth_profile_cm;
figure_data.sample_thickness_cm = sample_thickness_cm;
figure_data.scenarios = scenarios;

if nargin >= 1 && ~isempty(data_file)
    save(data_file, 'figure_data');
end

end



function fig = plot_figure03(figure_data, settings)

if nargin < 2 || isempty(settings)
    settings = struct();
end

col = figure_data.col;
nuclide_names = figure_data.nuclide_names;
nuclide_cols = figure_data.nuclide_cols;
axis_font_size = figure_data.axis_font_size;
legend_font_size = figure_data.legend_font_size;
model_start_ka = figure_data.model_start_ka;
simple_history = figure_data.simple_history;
time_demo_ka = figure_data.time_demo_ka;
N_time_norm = figure_data.N_time_norm;
depth_prod_cm = figure_data.depth_prod_cm;
total_rel_be10 = figure_data.total_rel_be10;
total_rel_c14 = figure_data.total_rel_c14;
total_rel_al26 = figure_data.total_rel_al26;
spall_frac_be10 = figure_data.spall_frac_be10;
spall_frac_c14 = figure_data.spall_frac_c14;
spall_frac_al26 = figure_data.spall_frac_al26;
burial_kyr = figure_data.burial_kyr;
burial_remaining = figure_data.burial_remaining;
relative_N = figure_data.relative_N;
surface_scenario_order = figure_data.surface_scenario_order;
surface_scenario_labels = figure_data.surface_scenario_labels;
scenarios = figure_data.scenarios;
scenario_order_depth = figure_data.depth_scenario_order;
depth_profile_cm = figure_data.depth_profile_cm;

fig = figure('Color','w','Position',[80 80 1350 860]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'loose');

ax1 = nexttile(tl, 1);
hold(ax1, 'on')
lineStyle = ['-' '-' '--'];

h_bur = patch(ax1, [simple_history.burial_end_ka simple_history.burial_start_ka ...
    simple_history.burial_start_ka simple_history.burial_end_ka], ...
    [0 0 1.08 1.08], col.buried, ...
    'FaceAlpha', 0.24, 'EdgeColor', 'none');

h_time = gobjects(1,3);
for kk = 1:3
    h_time(kk) = plot(ax1, time_demo_ka, N_time_norm(kk,:), lineStyle(kk), ...
        'Color', nuclide_cols(kk,:), 'LineWidth', 2.5);
end

set(ax1, 'XLim', [0 model_start_ka], 'YLim', [0 1.08], ...
    'Box', 'on', 'Layer', 'top', 'FontSize', axis_font_size)
grid(ax1, 'on'); ax1.GridAlpha = 0.16;
xlabel(ax1, 'Time (ka)')
ylabel(ax1, 'Normalised concentration')
legend(ax1, [h_time(:)' h_bur], ...
    {'^{10}Be','^{14}C','^{26}Al','Buried interval'}, ...
    'Location', 'southwest', 'Box', 'off', 'FontSize', legend_font_size)

ax2 = nexttile(tl, 2);
hold(ax2, 'on')
panel_b_ylim = [0 300];
panel_b_keep = depth_prod_cm >= panel_b_ylim(1) & depth_prod_cm <= panel_b_ylim(2);
panel_b_depth_cm = depth_prod_cm(panel_b_keep);

h_be_total = plot(ax2, total_rel_be10(panel_b_keep), panel_b_depth_cm, ...
    '-', 'Color', col.be10, 'LineWidth', 2.5, 'Clipping', 'on');
h_c14_total = plot(ax2, total_rel_c14(panel_b_keep), panel_b_depth_cm, ...
    '-', 'Color', col.c14, 'LineWidth', 2.5, 'Clipping', 'on');
h_al26_total = plot(ax2, total_rel_al26(panel_b_keep), panel_b_depth_cm, ...
    '-', 'Color', col.al26, 'LineWidth', 2.8, 'Clipping', 'on');

set(ax2, 'YDir', 'reverse', 'XLim', [0 1.05], 'YLim', panel_b_ylim, ...
    'Box', 'on', 'Layer', 'top', 'FontSize', axis_font_size, ...
    'Clipping', 'on')
grid(ax2, 'on'); ax2.GridAlpha = 0.16;
xlabel(ax2, 'Relative total production rate')
ylabel(ax2, 'Depth below surface (cm)')

drawnow
ax2_ratio = axes('Units', ax2.Units, ...
    'Position', ax2.Position, ...
    'Color', 'none', ...
    'XAxisLocation', 'top', ...
    'YAxisLocation', 'right', ...
    'YDir', 'reverse', ...
    'YLim', panel_b_ylim, ...
    'YTick', [], ...
    'Box', 'off', ...
    'Layer', 'top', ...
    'Clipping', 'on', ...
    'FontSize', axis_font_size);
hold(ax2_ratio, 'on')
set(ax2_ratio, 'XLim', [0 1], 'YLim', panel_b_ylim)

h_spall_be10 = plot(ax2_ratio, spall_frac_be10(panel_b_keep), panel_b_depth_cm, ...
    '--', 'Color', col.be10, 'LineWidth', 1.7, 'Clipping', 'on');
h_spall_c14 = plot(ax2_ratio, spall_frac_c14(panel_b_keep), panel_b_depth_cm, ...
    '--', 'Color', col.c14, 'LineWidth', 1.7, 'Clipping', 'on');
h_spall_al26 = plot(ax2_ratio, spall_frac_al26(panel_b_keep), panel_b_depth_cm, ...
    '--', 'Color', col.al26, 'LineWidth', 1.7, 'Clipping', 'on');
set([h_spall_be10 h_spall_c14 h_spall_al26], 'Clipping', 'on')

xlab_ratio = xlabel(ax2_ratio, 'Spallogenic fraction of total production');
xlab_ratio.Units = 'normalized';
xlab_ratio.Position(2) = 1.08;

panel_b_overlay_link = linkprop([ax2 ax2_ratio], {'Position'});
if ~isstruct(fig.UserData)
    fig.UserData = struct();
end
fig.UserData.panel_b_overlay_link = panel_b_overlay_link;

legend(ax2, [h_be_total h_c14_total h_al26_total], ...
    {'^{10}Be','^{14}C','^{26}Al'}, ...
    'Location', 'southeast', 'Box', 'off', 'FontSize', legend_font_size)

ax3 = nexttile(tl, 3);
hold(ax3, 'on')
for kk = 1:3
    plot(ax3, burial_kyr, burial_remaining(kk,:), '-', 'Color', nuclide_cols(kk,:), ...
        'LineWidth', 2.5)
end
set(ax3, 'XLim', [0 80], 'YLim', [0 1.05], 'Box', 'on', 'Layer', 'top', 'FontSize', axis_font_size)
grid(ax3, 'on'); ax3.GridAlpha = 0.16;
xlabel(ax3, 'Burial duration (kyr)')
ylabel(ax3, 'Fraction remaining')
legend(ax3, nuclide_names, 'Location', 'best', 'Box', 'off', 'FontSize', legend_font_size)

ax4 = nexttile(tl, 4);
hold(ax4, 'on')
b = bar(ax4, relative_N, 'grouped');
set(b, 'BarWidth', 0.68);
for kk = 1:3
    b(kk).FaceColor = nuclide_cols(kk,:);
    b(kk).EdgeColor = [0.20 0.20 0.20];
    b(kk).LineWidth = 0.45;
end
plot(ax4, [0.5 numel(surface_scenario_order)+0.5], [1 1], ':', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.3)

ylim_max = 1.3;
set(ax4, 'XLim', [0.5 numel(surface_scenario_order)+0.5], 'YLim', [0 ylim_max], ...
    'XTick', 1:numel(surface_scenario_order), 'XTickLabel', surface_scenario_labels, ...
    'Box', 'on', 'Layer', 'top', 'FontSize', axis_font_size)
xtickangle(ax4, 25)
grid(ax4, 'on'); ax4.GridAlpha = 0.16;
ylabel(ax4, 'Concentration relative to constant exposure')
legend(ax4, nuclide_names, 'Location', 'NorthEast', 'Box', 'off', 'FontSize', legend_font_size)

ax5 = nexttile(tl, 5, [1 2]);
hold(ax5, 'on')

baseline_surface_10 = scenarios.baseline.profile.N10(1);
xvals_baseline = scenarios.baseline.profile.N10 ./ baseline_surface_10;
plot(ax5, xvals_baseline, depth_profile_cm, ...
    '-', 'Color', col.baseline, 'LineWidth', 2.8, 'DisplayName', 'Constant exposure')
plot(ax5, xvals_baseline(1), 0, 's', ...
    'Color', col.baseline, 'MarkerFaceColor', col.baseline, ...
    'MarkerSize', 10, 'HandleVisibility', 'off')

for ss = 2:numel(scenario_order_depth)
    nm = scenario_order_depth{ss};
    xvals = scenarios.(nm).profile.N10 ./ baseline_surface_10;
    plot(ax5, xvals, depth_profile_cm, '-', ...
        'Color', scenarios.(nm).colour, ...
        'LineWidth', 2.0, ...
        'DisplayName', scenarios.(nm).label)
    plot(ax5, xvals(1), 0, 's', ...
        'Color', scenarios.(nm).colour, ...
        'MarkerFaceColor', scenarios.(nm).colour, ...
        'MarkerSize', 10, 'HandleVisibility', 'off')
end

xmax = 1;
set(ax5, 'YDir', 'reverse', 'XLim', [0 xmax], 'YLim', [0 max(depth_profile_cm)], ...
    'Box', 'on', 'Layer', 'top', 'FontSize', axis_font_size)
grid(ax5, 'on'); ax5.GridAlpha = 0.16;
xlabel(ax5, 'Normalised ^{10}Be concentration')
ylabel(ax5, 'Depth below surface (cm)')
legend(ax5, 'Location', 'southeast', 'Box', 'off', 'FontSize', legend_font_size, 'NumColumns', 1)

drawnow
ax2_ratio.Position = ax2.Position;

end




function nm = scenario_field_name(prefix,value,suffix)

  if abs(value - round(value)) < 1e-10
      value_text = sprintf('%d',round(value));
  else
      value_text = sprintf('%.4f',value);
      value_text = regexprep(value_text,'0+$','');
      value_text = regexprep(value_text,'\.$','');
  end

  value_text = strrep(value_text,'.','p');
  value_text = strrep(value_text,'-','m');

  nm = [prefix '_' value_text suffix];
  nm = regexprep(nm,'[^A-Za-z0-9_]','_');

end


function r = safe_ratio(numer,denom)

  r = numer ./ denom;
  r(~isfinite(r) | denom <= 0 | numer <= 0) = NaN;

end


function N = compute_surface_sensitivity_concentrations(scenario_order,scenarios,prod_profiles,z_gcm2,model_start_ka,lambda_vec,rock_density,ice_density)

  N = nan(numel(scenario_order),3);

  for ii = 1:numel(scenario_order)
      nm = scenario_order{ii};
      sc = scenarios.(nm);

      switch sc.group
          case 'baseline'
              P = production_at_mass_depth(prod_profiles,z_gcm2,0);
              N(ii,:) = integrate_constant_production(P,lambda_vec,model_start_ka);

          case 'burial'
              P = production_at_mass_depth(prod_profiles,z_gcm2,0);
              N(ii,:) = integrate_exposure_before_recent_burial(P, ...
                  lambda_vec,model_start_ka,sc.value);

          case 'ice_cover'
              z_cover_gcm2 = sc.value .* 100 .* ice_density;
              P = production_at_mass_depth(prod_profiles,z_gcm2,z_cover_gcm2);
              N(ii,:) = integrate_constant_production(P,lambda_vec,model_start_ka);

          case 'subaerial'
              N(ii,:) = integrate_subaerial_erosion(prod_profiles,z_gcm2, ...
                  lambda_vec,sc.value,model_start_ka,rock_density);

          otherwise
              error('Unsupported surface-sensitivity group: %s',sc.group)
      end
  end

end


function P = production_at_mass_depth(prod_profiles,z_gcm2,z_query_gcm2)

  P = [ ...
      interp1(z_gcm2,prod_profiles.total10,z_query_gcm2,'linear','extrap'), ...
      interp1(z_gcm2,prod_profiles.total14,z_query_gcm2,'linear','extrap'), ...
      interp1(z_gcm2,prod_profiles.total26,z_query_gcm2,'linear','extrap')];

  P(P < 0) = 0;

end


function N = integrate_constant_production(P,lambda_vec,duration_ka)

  if duration_ka <= 0
      N = zeros(1,3);
      return
  end

  t_yr = linspace(0,duration_ka .* 1000,2001);
  N = nan(1,3);

  for kk = 1:3
      N(kk) = trapz(t_yr,P(kk) .* exp(-lambda_vec(kk) .* t_yr));
  end

end


function N = integrate_exposure_before_recent_burial(P,lambda_vec,model_start_ka,burial_duration_ka)

  burial_duration_ka = max(0,min(burial_duration_ka,model_start_ka));

  if burial_duration_ka >= model_start_ka
      N = zeros(1,3);
      return
  end

  t_yr = linspace(burial_duration_ka .* 1000,model_start_ka .* 1000,3001);
  N = nan(1,3);

  for kk = 1:3
      N(kk) = trapz(t_yr,P(kk) .* exp(-lambda_vec(kk) .* t_yr));
  end

end


function N = integrate_subaerial_erosion(prod_profiles,z_gcm2,lambda_vec,erosion_mmka,duration_ka,rock_density)

  if duration_ka <= 0
      N = zeros(1,3);
      return
  end

  t_yr = linspace(0,duration_ka .* 1000,4001);

  erosion_gcm2yr = erosion_mmka .* 0.1 ./ 1000 .* rock_density;
  z_t = erosion_gcm2yr .* t_yr;

  P10 = interp1(z_gcm2,prod_profiles.total10,z_t,'linear','extrap');
  P14 = interp1(z_gcm2,prod_profiles.total14,z_t,'linear','extrap');
  P26 = interp1(z_gcm2,prod_profiles.total26,z_t,'linear','extrap');

  P10(P10 < 0) = 0;
  P14(P14 < 0) = 0;
  P26(P26 < 0) = 0;

  N = [ ...
      trapz(t_yr,P10 .* exp(-lambda_vec(1) .* t_yr)), ...
      trapz(t_yr,P14 .* exp(-lambda_vec(2) .* t_yr)), ...
      trapz(t_yr,P26 .* exp(-lambda_vec(3) .* t_yr))];

end


function inputs = base_periods_inputs(rock_density,model_start_ka)

  inputs = struct();
  inputs.mids_type = 'exposure';
  inputs.expo_mids = model_start_ka ./ 2;
  inputs.rand_start_t = model_start_ka;
  inputs.rand_expo_duration = model_start_ka;
  inputs.recent_exp = [];
  inputs.recent_expo_sample = [];

  inputs.density_ice = 0.917;
  inputs.density_snow = inputs.density_ice;

  inputs.rock_density = rock_density;
  inputs.core_density = rock_density;
  inputs.suppress_progress = true;

  inputs.rand_subaerial_ero = 0;
  inputs.rand_subglacial_ero = 0;
  inputs.initial_inventory_mode = 'zero';

  inputs.fm_options = struct();
  inputs.fm_options.time_dependent_scaling = false;
  inputs.fm_options.time_dependent_cover = false;
  inputs.fm_options.time_dependent_erosion = false;
  inputs.fm_options.use_full_intervals = false;

end


function inputs = make_constant_exposure_inputs(base_inputs,subaerial_ero_mmka,ice_cover_m)

  inputs = base_inputs;
  model_start_ka = base_inputs.rand_start_t;

  inputs.expo_mids = model_start_ka ./ 2;
  inputs.rand_expo_duration = model_start_ka;
  inputs.rand_subaerial_ero = subaerial_ero_mmka;
  inputs.rand_subglacial_ero = 0;

  if ice_cover_m > 0
      inputs.rand_snow_depth = ice_cover_m;
  elseif isfield(inputs,'rand_snow_depth')
      inputs = rmfield(inputs,'rand_snow_depth');
  end

end


function inputs = make_exposure_then_recent_burial_inputs(base_inputs,burial_duration_ka)

  inputs = base_inputs;
  model_start_ka = base_inputs.rand_start_t;

  burial_duration_ka = max(0,min(burial_duration_ka,model_start_ka - 0.001));
  exposure_duration_ka = max(0.001,model_start_ka - burial_duration_ka);

  inputs.expo_mids = burial_duration_ka + exposure_duration_ka ./ 2;
  inputs.rand_expo_duration = exposure_duration_ka;
  inputs.rand_subaerial_ero = 0;
  inputs.rand_subglacial_ero = 0;

  if isfield(inputs,'rand_snow_depth')
      inputs = rmfield(inputs,'rand_snow_depth');
  end

end


function N = forward_integrate_simple_history(time_ka_old_to_young,production_rate,lambda_vec,burial_start_ka,burial_end_ka)

  n_nuclides = numel(production_rate);
  n_steps = numel(time_ka_old_to_young);
  N = zeros(n_nuclides,n_steps);

  for ii = 2:n_steps
      t_old = time_ka_old_to_young(ii-1);
      t_young = time_ka_old_to_young(ii);
      t_mid = 0.5 .* (t_old + t_young);
      dt_yr = abs(t_old - t_young) .* 1000;

      is_buried = (t_mid <= burial_start_ka) && (t_mid >= burial_end_ka);

      if is_buried
          P = zeros(n_nuclides,1);
      else
          P = production_rate(:);
      end

      for kk = 1:n_nuclides
          l = lambda_vec(kk);
          if l > 0
              N(kk,ii) = N(kk,ii-1) .* exp(-l .* dt_yr) + ...
                  (P(kk) ./ l) .* (1 - exp(-l .* dt_yr));
          else
              N(kk,ii) = N(kk,ii-1) + P(kk) .* dt_yr;
          end
      end
  end

end


function profile = calculate_core_depth_profile_quiet(varargin)

  warning_state = warning;
  cleanup_obj = onCleanup(@() warning(warning_state));
  warning('off','all')
  profile = calculate_core_depth_profile(varargin{:});

end


function prod = get_model_production_profiles_quiet(varargin)

  warning_state = warning;
  cleanup_obj = onCleanup(@() warning(warning_state));
  warning('off','all')
  prod = get_model_production_profiles(varargin{:});

end


function prod = get_model_production_profiles(core_data,z_gcm2)

  template10 = find_first_template_with_fields(core_data,{'sf10','cp10'});
  template14 = find_first_template_with_fields(core_data,{'sf14','cp14'});
  template26 = find_first_template_with_fields(core_data,{'sf26','cp26'});

  if isempty(template10)
      error('No datum with native 10Be production fields found for Panel B.');
  end
  if isempty(template14)
      error('No datum with native 14C production fields found for Panel B.');
  end
  if isempty(template26)
      error(['No datum with native 26Al production fields found for Panel B. ', ...
          'Use activate_first_sample_all_nuclides_for_production before get_pars().']);
  end

  pp = template10.pp;

  [P10,~,Ps10,Pmu10,~,~] = prodz1026( ...
      z_gcm2,pp,template10.sf10{1},template10.cp10{1});
  [P14,Ps14,Pmu14] = prodz14( ...
      z_gcm2,pp,template14.sf14{1},template14.cp14{1});
  [~,P26,~,~,Ps26,Pmu26] = prodz1026( ...
      z_gcm2,pp,template26.sf26{1},template26.cp26{1});

  if all(~isfinite(P26)) || all(~isfinite(Pmu26)) || max(abs(Pmu26(:)),[],'omitnan') <= 0
      error(['26Al production was requested, but the native 26Al muon profile ', ...
          'is missing or zero. Check get_pars/sample nuclide flags before plotting Panel B.']);
  end

  prod = struct();
  prod.z_gcm2 = z_gcm2;
  prod.total10 = P10;
  prod.spall10 = Ps10;
  prod.muon10 = Pmu10;
  prod.total14 = P14;
  prod.spall14 = Ps14;
  prod.muon14 = Pmu14;
  prod.total26 = P26;
  prod.spall26 = Ps26;
  prod.muon26 = Pmu26;

end


function template = find_first_template_with_fields(core_data,field_names)

  template = [];
  for ii = 1:numel(core_data)
      if isempty(core_data{ii})
          continue
      end
      s = core_data{ii};
      ok = true;
      for jj = 1:numel(field_names)
          fn = field_names{jj};
          ok = ok && isfield(s,fn) && ~isempty(s.(fn));
      end
      if ok
          template = s;
          return
      end
  end

end


function sample_data_prod = activate_first_sample_all_nuclides_for_production(sample_data_raw)

  sample_data_prod = sample_data_raw;

  if iscell(sample_data_prod)
      idx = [];
      for ii = 1:numel(sample_data_prod)
          if ~isempty(sample_data_prod{ii})
              idx = ii;
              break
          end
      end
      if isempty(idx)
          error('No sample found when preparing production-only data.');
      end
      s = activate_all_nuclide_flags_in_sample(sample_data_prod{idx});
      sample_data_prod = sample_data_prod(idx);
      sample_data_prod{1} = s;

  elseif isstruct(sample_data_prod)
      idx = 1;
      if numel(sample_data_prod) > 1
          sample_data_prod = sample_data_prod(idx);
      end
      sample_data_prod = activate_all_nuclide_flags_in_sample(sample_data_prod);

  else
      error('Unsupported sample_data type for production-only activation.');
  end

end


function s = activate_all_nuclide_flags_in_sample(s)

  s.nuclide10 = 1;
  s.nuclide14 = 1;
  s.nuclide26 = 1;

  if ~isfield(s,'N10') || isempty(s.N10) || ~isfinite(s.N10)
      s.N10 = 1;
  end
  if ~isfield(s,'dN10') || isempty(s.dN10) || ~isfinite(s.dN10) || s.dN10 <= 0
      s.dN10 = 0.1;
  end
  if ~isfield(s,'N14') || isempty(s.N14) || ~isfinite(s.N14)
      s.N14 = 1;
  end
  if ~isfield(s,'dN14') || isempty(s.dN14) || ~isfinite(s.dN14) || s.dN14 <= 0
      s.dN14 = 0.1;
  end
  if ~isfield(s,'N26') || isempty(s.N26) || ~isfinite(s.N26)
      s.N26 = 1;
  end
  if ~isfield(s,'dN26') || isempty(s.dN26) || ~isfinite(s.dN26) || s.dN26 <= 0
      s.dN26 = 0.1;
  end

end


function C = shade_series(base_colour,n)

  C = nan(n,3);
  mix_with_white = linspace(0.62,0.04,n);
  for ii = 1:n
      C(ii,:) = mix_with_white(ii) .* [1 1 1] + ...
          (1 - mix_with_white(ii)) .* base_colour;
  end

end
