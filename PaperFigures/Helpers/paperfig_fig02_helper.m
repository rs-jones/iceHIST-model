%% Function to set up and run model for Figure 02
% Demonstration of the iceHIST model suite.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu

function varargout = paperfig_fig02_helper(action, varargin)

switch lower(char(action))
    case 'required_functions'
        varargout{1} = {};
    case 'build'
        varargout{1} = build_figure02_data(varargin{:});
    case 'plot'
        varargout{1} = plot_figure02(varargin{:});
    otherwise
        error('Unknown helper action: %s', action);
end

end

function figure_data = build_figure02_data(data_file, settings)

if nargin < 2 || isempty(settings)
    settings = struct();
end

t_ka = linspace(0, 120, 1201);

col = struct();
col.one_const   = [0.05 0.25 0.55];
col.one_linear  = [0.20 0.50 0.85];
col.period_a    = [0.45 0.20 0.60];
col.period_b    = [0.75 0.35 0.80];
col.driver      = [0.45 0.45 0.45];
col.ts_low      = [0.15 0.55 0.35];
col.ts_high     = [0.60 0.75 0.25];
col.ice_linear  = [0.10 0.45 0.80];
col.ice_multi   = [0.72 0.54 0.08];
col.ice_cyclic  = [0.85 0.40 0.10];
col.ensemble    = [0.70 0.70 0.70];

schematic = struct();

one_const = zeros(size(t_ka));
one_const(t_ka > 15) = 0.78;
one_linear = 0.88 .* min(max((t_ka - 10) ./ (60 - 10), 0), 1);

schematic.OneStage.time_ka = t_ka;
schematic.OneStage.constant_cover = one_const;
schematic.OneStage.linear_thinning = one_linear;

period_a = 0.78 .* ones(size(t_ka));
period_a_centres_ka = [12 45 82];
period_a_duration_ka = 12;
for ii = 1:numel(period_a_centres_ka)
    period_a(abs(t_ka - period_a_centres_ka(ii)) <= period_a_duration_ka/2) = 0;
end

period_b = 0.86 .* ones(size(t_ka));
period_b_centres_ka = [22 62 100];
period_b_duration_ka = 18;
for ii = 1:numel(period_b_centres_ka)
    period_b(abs(t_ka - period_b_centres_ka(ii)) <= period_b_duration_ka/2) = 0;
end

schematic.DynamicPeriods.time_ka = t_ka;
schematic.DynamicPeriods.example_periods_A = period_a;
schematic.DynamicPeriods.example_periods_B = period_b;
schematic.DynamicPeriods.example_periods_A_centres_ka = period_a_centres_ka;
schematic.DynamicPeriods.example_periods_B_centres_ka = period_b_centres_ka;
schematic.DynamicPeriods.example_periods_A_duration_ka = period_a_duration_ka;
schematic.DynamicPeriods.example_periods_B_duration_ka = period_b_duration_ka;

driver = 0.50 ...
    + 0.23 .* sin(2*pi*(t_ka + 5)./43) ...
    + 0.10 .* sin(2*pi*(t_ka - 8)./18) ...
    + 0.08 .* cos(2*pi*t_ka./80) ...
    + 0.09 .* (t_ka ./ max(t_ka));
driver = (driver - min(driver)) ./ (max(driver) - min(driver));

threshold_low  = 0.45;
threshold_high = 0.65;
ts_low_threshold_cover  = 0.78 .* double(driver < threshold_low);
ts_high_threshold_cover = 0.88 .* double(driver < threshold_high);

schematic.TimeSeries.time_ka = t_ka;
schematic.TimeSeries.driver = driver;
schematic.TimeSeries.threshold_low = threshold_low;
schematic.TimeSeries.threshold_high = threshold_high;
schematic.TimeSeries.low_threshold_cover = ts_low_threshold_cover;
schematic.TimeSeries.high_threshold_cover = ts_high_threshold_cover;

ice_linear = build_linear_ice_surface_schematic(t_ka);
ice_multi  = build_piecewise_ice_surface_schematic(t_ka);
ice_cyclic = build_raised_cosine_ice_surface_schematic(t_ka);

rng(42);
n_ensemble = 12;
ice_ensemble = nan(n_ensemble, numel(t_ka));
for ii = 1:n_ensemble
    period_i = 30 + 22*rand();
    phase_i  = 35*rand();
    amp_i    = 0.42 + 0.18*rand();
    base_i   = 0.20 + 0.14*rand();
    trend_i  = 0.10 .* (t_ka ./ max(t_ka)) - 0.03;
    ice_ensemble(ii,:) = base_i + trend_i ...
        + amp_i .* (1 + cos(2*pi*(t_ka + phase_i)./period_i)) ./ 2 ...
        + 0.07 .* sin(2*pi*(t_ka + 5*ii)./21);
    ice_ensemble(ii,:) = clip01(ice_ensemble(ii,:));
end

schematic.IceSurface.time_ka = t_ka;
schematic.IceSurface.linear_thinning = ice_linear;
schematic.IceSurface.multistage_piecewise = ice_multi;
schematic.IceSurface.cyclic_curve = ice_cyclic;
schematic.IceSurface.imported_ensemble = ice_ensemble;
schematic.IceSurface.sample_exposure_reference = 0.52;

figure_data = struct();
figure_data.t_ka = t_ka;
figure_data.col = col;
figure_data.schematic = schematic;
figure_data.one_const = one_const;
figure_data.one_linear = one_linear;
figure_data.period_a = period_a;
figure_data.period_b = period_b;
figure_data.period_a_centres_ka = period_a_centres_ka;
figure_data.period_b_centres_ka = period_b_centres_ka;
figure_data.driver = driver;
figure_data.threshold_low = threshold_low;
figure_data.threshold_high = threshold_high;
figure_data.ts_low_threshold_cover = ts_low_threshold_cover;
figure_data.ts_high_threshold_cover = ts_high_threshold_cover;
figure_data.n_ensemble = n_ensemble;

if nargin >= 1 && ~isempty(data_file)
    save(data_file, 'figure_data');
end

end

function fig = plot_figure02(figure_data, settings)

if nargin < 2 || isempty(settings)
    settings = struct();
end

t_ka = figure_data.t_ka;
col = figure_data.col;
schematic = figure_data.schematic;

one_const = figure_data.one_const;
one_linear = figure_data.one_linear;
period_a = figure_data.period_a;
period_b = figure_data.period_b;
period_a_centres_ka = figure_data.period_a_centres_ka;
period_b_centres_ka = figure_data.period_b_centres_ka;
driver = figure_data.driver;
threshold_low = figure_data.threshold_low;
threshold_high = figure_data.threshold_high;
ts_low_threshold_cover = figure_data.ts_low_threshold_cover;
ts_high_threshold_cover = figure_data.ts_high_threshold_cover;
ice_ensemble = schematic.IceSurface.imported_ensemble;
ice_linear = schematic.IceSurface.linear_thinning;
ice_multi = schematic.IceSurface.multistage_piecewise;
ice_cyclic = schematic.IceSurface.cyclic_curve;
n_ensemble = figure_data.n_ensemble;

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 22 23]);
tl = tiledlayout(fig, 4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(tl, 1);
hold(ax1, 'on')
h_one_const = plot(ax1, t_ka, one_const, '-', 'Color', col.one_const, 'LineWidth', 2.2);
h_one_linear = plot(ax1, t_ka, one_linear, '-', 'Color', col.one_linear, 'LineWidth', 2.2);
add_state_labels(ax1)
format_schematic_axis(ax1)
ylabel(ax1, {'Relative','cover'})
lgd1 = legend(ax1, [h_one_const h_one_linear], ...
    {'Constant cover burial','Linear thinning'}, ...
    'Location', 'eastoutside', 'Box', 'off');
add_legend_title(lgd1, 'OneStage')

ax2 = nexttile(tl, 2);
hold(ax2, 'on')
h_period_a = stairs(ax2, t_ka, period_a, '-', 'Color', col.period_a, 'LineWidth', 2.1);
h_period_b = stairs(ax2, t_ka, period_b, '-', 'Color', col.period_b, 'LineWidth', 2.1);
h_period_a_centre = plot_period_centres(ax2, period_a_centres_ka, col.period_a);
h_period_b_centre = plot_period_centres(ax2, period_b_centres_ka, col.period_b);
add_state_labels(ax2)
format_schematic_axis(ax2)
ylabel(ax2, {'Relative','cover'})
lgd2 = legend(ax2, [h_period_a h_period_a_centre h_period_b h_period_b_centre], ...
    {'Example periods A','A period centres','Example periods B','B period centres'}, ...
    'Location', 'eastoutside', 'Box', 'off');
add_legend_title(lgd2, 'DynamicPeriods')

ax3 = nexttile(tl, 3);
hold(ax3, 'on')
h_driver = plot(ax3, t_ka, driver, '-', 'Color', col.driver, 'LineWidth', 1.5);
h_low_thr = plot(ax3, t_ka, threshold_low.*ones(size(t_ka)), '--', 'Color', col.ts_low, 'LineWidth', 1.1);
h_high_thr = plot(ax3, t_ka, threshold_high.*ones(size(t_ka)), '--', 'Color', col.ts_high, 'LineWidth', 1.1);
h_low_hist = stairs(ax3, t_ka, ts_low_threshold_cover, '-', 'Color', col.ts_low, 'LineWidth', 2.0);
h_high_hist = stairs(ax3, t_ka, ts_high_threshold_cover, '-', 'Color', col.ts_high, 'LineWidth', 2.0);
add_state_labels(ax3)
format_schematic_axis(ax3)
ylabel(ax3, {'Relative driver','or cover'})
lgd3 = legend(ax3, [h_driver h_low_thr h_high_thr h_low_hist h_high_hist], ...
    {'Driver','Low threshold','High threshold','Low-threshold history','High-threshold history'}, ...
    'Location', 'eastoutside', 'Box', 'off');
add_legend_title(lgd3, 'TimeSeries')

ax4 = nexttile(tl, 4);
hold(ax4, 'on')
h_ensemble = gobjects(1,1);
for ii = 1:n_ensemble
    if ii == 1
        h_ensemble = plot(ax4, t_ka, ice_ensemble(ii,:), '-', 'Color', col.ensemble, 'LineWidth', 0.7);
    else
        plot(ax4, t_ka, ice_ensemble(ii,:), '-', 'Color', col.ensemble, 'LineWidth', 0.7, ...
            'HandleVisibility', 'off')
    end
end
h_ice_linear = plot(ax4, t_ka, ice_linear, '-', 'Color', col.ice_linear, 'LineWidth', 2.2);
h_ice_multi = plot(ax4, t_ka, ice_multi, '-', 'Color', col.ice_multi, 'LineWidth', 2.2);
h_ice_cyclic = plot(ax4, t_ka, ice_cyclic, '-', 'Color', col.ice_cyclic, 'LineWidth', 2.2);
h_ref = plot(ax4, [min(t_ka) max(t_ka)], schematic.IceSurface.sample_exposure_reference.*[1 1], ...
    ':', 'Color', [0 0 0], 'LineWidth', 1.5);
add_state_labels(ax4)
format_schematic_axis(ax4)
ylabel(ax4, {'Relative','ice surface'})
xlabel(ax4, 'Time')
lgd4 = legend(ax4, [h_ensemble h_ice_linear h_ice_multi h_ice_cyclic h_ref], ...
    {'Imported ice surfaces','Linear thinning','Multistage piecewise','Cyclic curve','Sample reference'}, ...
    'Location', 'eastoutside', 'Box', 'off');
add_legend_title(lgd4, 'IceSurface')


end


function y = clip01(y)
y(y < 0) = 0;
y(y > 1) = 1;
end

function y = build_linear_ice_surface_schematic(t_ka)
thinning_end_ka = 6;
start_ka = 90;
final_level = 0.22;
initial_level = 0.90;

f = min(max((t_ka - thinning_end_ka) ./ (start_ka - thinning_end_ka),0),1);
y = final_level + (initial_level - final_level) .* f;
y(t_ka > start_ka) = initial_level;
y = clip01(y);
end

function y = build_piecewise_ice_surface_schematic(t_ka)
node_time_ka = [0 10 25 37 65 120];
node_level = [0.55 0.70 0.35 0.35 0.90 0.90];

y = interp1(node_time_ka,node_level,t_ka,'linear','extrap');
y = clip01(y);
end

function y = build_raised_cosine_ice_surface_schematic(t_ka)
baseline = 0.30;
amplitude = 0.55;
period_ka = 42;
phase = 0.15; % fraction of one cycle

theta = 2 .* pi .* (t_ka ./ period_ka + phase);
y = baseline + amplitude .* (1 + cos(theta)) ./ 2;
y = clip01(y);
end

function h = plot_period_centres(ax,centre_times_ka,line_col)
h = gobjects(1,1);
for ii = 1:numel(centre_times_ka)
    if ii == 1
        h = plot(ax,[centre_times_ka(ii) centre_times_ka(ii)],[-0.02 1.02], ...
            ':','Color',line_col,'LineWidth',1.5);
    else
        plot(ax,[centre_times_ka(ii) centre_times_ka(ii)],[-0.02 1.02], ...
            ':','Color',line_col,'LineWidth',1.5,'HandleVisibility','off');
    end
end
end

function format_schematic_axis(ax)
set(ax,'XLim',[0 120], ...
       'XTick',[0 120], ...
       'XTickLabel',{'Present','Past'}, ...
       'YLim',[-0.05 1.05], ...
       'YTick',[0 0.5 1], ...
       'YTickLabel',{'0','0.5','1'}, ...
       'Box','on', ...
       'Layer','top', ...
       'FontSize',8)
grid(ax,'on')
ax.GridAlpha = 0.18;
end

function add_state_labels(ax)
text(ax,2,0.06,'exposed','FontSize',8,'Color',[0.25 0.25 0.25])
text(ax,2,0.95,'buried / covered','FontSize',8,'Color',[0.25 0.25 0.25])
end

function add_legend_title(lgd, title_text)
% Add a legend title while remaining compatible with older MATLAB releases.
try
    lgd_title = title(lgd, title_text);
    if isprop(lgd_title, 'FontWeight')
        lgd_title.FontWeight = 'bold';
    end
catch
    if isprop(lgd, 'Title') && isprop(lgd.Title, 'String')
        lgd.Title.String = title_text;
        if isprop(lgd.Title, 'FontWeight')
            lgd.Title.FontWeight = 'bold';
        end
    end
end
end

