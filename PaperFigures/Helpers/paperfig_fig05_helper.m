%% Function to set up and run model for Figure 05
% Demonstration of the iceHIST model suite.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu

function varargout = paperfig_fig05_helper(action, varargin)

switch lower(char(action))
    case 'required_functions'
        varargout{1} = { 'get_data_101426', 'get_pars', 'prepare_model_data_for_forward', 'timeseries_core', 'timeseries_transect', 'time_series_logical' };
    case 'build'
        [varargout{1:nargout}] = build_figure05_timeseries_driver_data(varargin{:});
    case 'plot'
        varargout{1} = plot_figure05_timeseries_driver_flexibility(varargin{:});
    otherwise
        error('Unknown helper action: %s', action);
end

end


function figure_data = build_figure05_timeseries_driver_data(data_file, run_options)

    if nargin < 2 || isempty(run_options)
        run_options = struct();
    end
    if ~isfield(run_options, 'MC_iterations') || isempty(run_options.MC_iterations)
        run_options.MC_iterations = 1000;
    end
    if ~isfield(run_options, 'model_time_ka') || isempty(run_options.model_time_ka)
        run_options.model_time_ka = 500;
    end

    fprintf('Building Figure 05 data with TimeSeries MC engines and multiple drivers...\n');

    scaling_model = 'LSDn';
    rock_density = 2.70;             % g cm^-3
    prod_max_depth_m = 1000;         % m
    production_rates = [];           % model defaults
    prod_max_depth_gcm2 = prod_max_depth_m .* 100 .* rock_density;
    model_interval = 1000;           % yr

    core_input_name = fullfile('Measured_datasets', 'exampleCoreData_101426');
    transect_input_name = fullfile('Measured_datasets', 'exampleTransectData_101426');

    nuclides_to_model = ["10Be", "14C", "26Al"];

    core_sample_data = get_data_101426(core_input_name);
    core_sample_data = get_pars(core_sample_data, scaling_model, prod_max_depth_gcm2, production_rates);
    core_data = prepare_data_for_forward_compat(core_sample_data, nuclides_to_model);

    transect_sample_data = get_data_101426(transect_input_name);
    transect_sample_data = get_pars(transect_sample_data, scaling_model, prod_max_depth_gcm2, production_rates);
    transect_data = prepare_data_for_forward_compat(transect_sample_data, nuclides_to_model);

    model_data_original.core = core_data;
    model_data_original.transect = transect_data;

    driver_specs = define_timeseries_driver_specs(run_options.model_time_ka);

    base_model_inputs = struct();
    base_model_inputs.nuclides = nuclides_to_model;
    base_model_inputs.acceptance_mode = 'reduced_chi2';
    base_model_inputs.reduced_chi2_threshold = 4;
    base_model_inputs.combine_mode = 'all';
    base_model_inputs.consistency_rule = 'all';

    base_model_inputs.initial_inventory_mode = 'zero';
    base_model_inputs.inheritance10_bnds = [];
    base_model_inputs.inheritance14_bnds = [];
    base_model_inputs.inheritance26_bnds = [];

    base_model_inputs.snow_depth_bnds = [];
    base_model_inputs.subaerial_erosion_bnds = [];
    base_model_inputs.subglacial_erosion_bnds = [];

    base_model_inputs.ice_cover_depth_m = 250;
    base_model_inputs.density_ice = 0.917;
    base_model_inputs.density_snow = 0.270;
    base_model_inputs.rock_density = rock_density;
    base_model_inputs.time_dependent_scaling = true;
    base_model_inputs.time_dependent_cover = false;
    base_model_inputs.time_dependent_erosion = false;
    base_model_inputs.fm_options = make_timeseries_fm_options(base_model_inputs);

    rel_unc.Be10 = 0.08;
    rel_unc.C14  = 0.10;
    rel_unc.Al26 = 0.09;
    synthetic_noise_scale = 0.12;

    n_cases = numel(driver_specs);
    cases = repmat(init_empty_case_struct(), 1, n_cases);

    for cc = 1:n_cases

        spec = driver_specs(cc);
        fprintf('\n--- TimeSeries driver case %d of %d: %s ---\n', cc, n_cases, spec.label);

        [driver, driver_file_used] = load_timeseries_driver_for_spec(spec);
        driver.data_use = spec.data_use;

        max_driver_ka = max(double(driver.time_series.data(:,1))) ./ 1000;
        truth_start_ka = min(spec.truth_start_ka, floor(max_driver_ka) - 1);
        if truth_start_ka < 20
            truth_start_ka = max(5, floor(max_driver_ka) - 1);
        end

        truth_params = choose_truth_params_for_driver(driver, model_interval, spec, truth_start_ka);

        model_inputs = base_model_inputs;
        model_inputs.threshold_frac_bnds = clamp_range([truth_params.threshold_frac - spec.fit_threshold_half_width, ...
                                                        truth_params.threshold_frac + spec.fit_threshold_half_width], 0, 1);
        if diff(model_inputs.threshold_frac_bnds) < 0.05
            model_inputs.threshold_frac_bnds = clamp_range([truth_params.threshold_frac - 0.05, truth_params.threshold_frac + 0.05], 0, 1);
        end

        upper_start = min(max(5, floor(max_driver_ka)), truth_params.start_time_ka + spec.fit_start_plus_ka);
        lower_start = max(5, truth_params.start_time_ka - spec.fit_start_minus_ka);
        if upper_start <= lower_start
            upper_start = min(max(5, floor(max_driver_ka)), lower_start + 1);
        end
        model_inputs.start_time_bnds = [lower_start upper_start];

        model_inputs.frac_buried_bnds = spec.frac_buried_bnds;

        truth_inputs = make_truth_inputs_timeseries(model_inputs, truth_params);

        truth_history = time_series_logical(driver.time_series, ...
            truth_params.threshold_frac, truth_params.start_time_ka .* 1000, ...
            driver.data_use, model_interval, truth_params.frac_buried);
        truth_metrics = summarise_timeseries_history(truth_history);

        fprintf('Synthetic truth: threshold fraction %.3f, threshold value %.4g, start %.1f ka, exposure periods %d.\n', ...
            truth_params.threshold_frac, truth_history.threshold, truth_params.start_time_ka, truth_metrics.n_exposure_periods);

        truth_core_original = timeseries_core(model_data_original.core, driver, truth_inputs, model_interval, 1, []);
        truth_transect_original = timeseries_transect(model_data_original.transect, driver, truth_inputs, model_interval, 1, []);

        synthetic_model_data.core = replace_measurements_from_timeseries_prediction( ...
            model_data_original.core, truth_core_original, rel_unc, synthetic_noise_scale, [spec.label ' core']);

        synthetic_model_data.transect = replace_measurements_from_timeseries_prediction( ...
            model_data_original.transect, truth_transect_original, rel_unc, synthetic_noise_scale, [spec.label ' transect']);

        synthetic_observation_table = build_synthetic_observation_table_timeseries( ...
            synthetic_model_data, truth_core_original, truth_transect_original);

        mc_inputs = make_mc_ready_timeseries_inputs(model_inputs, run_options.MC_iterations);
        mc_inputs.suppress_progress = false;

        fprintf('Running %d TimeSeries MC scenarios for core data (%s)...\n', run_options.MC_iterations, spec.label);
        bestfits_core = timeseries_core(synthetic_model_data.core, driver, mc_inputs, model_interval, run_options.MC_iterations, []);

        fprintf('Running %d TimeSeries MC scenarios for transect data (%s)...\n', run_options.MC_iterations, spec.label);
        bestfits_transect = timeseries_transect(synthetic_model_data.transect, driver, mc_inputs, model_interval, run_options.MC_iterations, []);

        bestfits_combined = combine_timeseries_core_transect_results(bestfits_core, bestfits_transect);

        history_metrics = build_all_timeseries_history_metrics(driver, mc_inputs, model_interval);
        selection = select_one_timeseries_set(bestfits_combined, run_options.MC_iterations, 30, 250, ...
            ['combined core+transect, ' spec.label]);
        products = build_timeseries_driver_products(history_metrics, selection);

        this_case = init_empty_case_struct();
        this_case.key = spec.key;
        this_case.label = spec.label;
        this_case.driver_file_used = driver_file_used;
        this_case.driver = driver;
        this_case.data_use = spec.data_use;
        this_case.model_inputs = model_inputs;
        this_case.mc_inputs = mc_inputs;
        this_case.truth.params = truth_params;
        this_case.truth.history = truth_history;
        this_case.truth.metrics = truth_metrics;
        this_case.truth.core_result_original = truth_core_original;
        this_case.truth.transect_result_original = truth_transect_original;
        this_case.synthetic.data = synthetic_model_data;
        this_case.synthetic.observation_table = synthetic_observation_table;
        this_case.bestfits_core = bestfits_core;
        this_case.bestfits_transect = bestfits_transect;
        this_case.bestfits_combined = bestfits_combined;
        this_case.history_metrics = history_metrics;
        this_case.selection = selection;
        this_case.products = products;

        cases(cc) = this_case;

    end

    figure_data = struct();
    figure_data.description = 'Figure 05 - TimeSeries driver flexibility';
    figure_data.inference_mode = 'Monte Carlo';
    figure_data.created_by = mfilename;
    figure_data.created_on = datestr(now);

    figure_data.model_interval_yr = model_interval;
    figure_data.scaling_model = scaling_model;
    figure_data.rock_density_g_cm3 = rock_density;
    figure_data.nuclides_modelled = nuclides_to_model;

    figure_data.MC_iterations = run_options.MC_iterations;
    figure_data.model_time_ka = run_options.model_time_ka;
    figure_data.cases = cases;

    figure_data.synthetic.relative_uncertainty = rel_unc;
    figure_data.synthetic.noise_scale = synthetic_noise_scale;

    figure_data.assumptions.inference_language = ...
        'Accepted MC-compatible histories are misfit-screened ensembles, not Bayesian posterior samples.';
    figure_data.assumptions.synthetic_data = ...
        'Example core and transect geometry/metadata are used with synthetic 10Be and in situ 14C concentrations generated separately from each known TimeSeries threshold history.';
    figure_data.assumptions.driver_comparison = ...
        'All driver examples use combined core+transect synthetic data; the plotted comparison is among time-series drivers, not among data types.';

    try_save_figure_data(data_file, figure_data);

end

function fig = plot_figure05_timeseries_driver_flexibility(figure_data)

    colours = driver_colours();
    c_truth = [0.05 0.05 0.05];

    exp_colour = [0.847, 0.371, 0.0078];
    bur_colour = [0.40, 0.66, 0.81];

    font_size = 10;
    label_font_size = 11;
    panel_font_size = 15;
    legend_font_size = 9;

    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 24 17]);
    set(fig, 'PaperUnits', 'centimeters', 'PaperPosition', [0 0 24 17], ...
        'PaperSize', [24 17], 'PaperPositionMode', 'auto');

    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'loose');

    axA = nexttile(tl, [1 2]);
    plot_timeseries_multi_driver_panel(axA, figure_data, colours, exp_colour, bur_colour, ...
        c_truth, font_size, label_font_size, legend_font_size);

    axB = nexttile(tl, 3);
    plot_threshold_by_driver_panel(axB, figure_data, colours, c_truth, ...
        font_size, label_font_size, legend_font_size);

    axC = nexttile(tl, 4);
    plot_history_metric_by_driver_panel(axC, figure_data, colours, c_truth, ...
        font_size, label_font_size, legend_font_size);

end

function plot_timeseries_multi_driver_panel(ax, figure_data, colours, exp_colour, bur_colour, c_truth, font_size, label_font_size, legend_font_size)

    axes(ax);
    hold(ax, 'on');

    n_cases = numel(figure_data.cases);
    row_height = 0.72;
    row_gap = 0.28;
    max_start_ka = 0;

    h_driver = plot(ax, NaN, NaN, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.1, ...
        'DisplayName', 'Normalised time series');
    h_interval = patch(ax, [NaN NaN NaN NaN], [NaN NaN NaN NaN], colours(1,:), 'FaceAlpha', 0.16, 'EdgeColor', 'none', ...
        'DisplayName', 'Accepted threshold interval');
    h_truth = plot(ax, NaN, NaN, '--', 'Color', c_truth, 'LineWidth', 1.3, ...
        'DisplayName', 'Synthetic threshold');
    h_exp = patch(ax, [NaN NaN NaN NaN], [NaN NaN NaN NaN], exp_colour, 'FaceAlpha', 0.85, 'EdgeColor', 'none', ...
        'DisplayName', 'Synthetic exposed');
    h_bur = patch(ax, [NaN NaN NaN NaN], [NaN NaN NaN NaN], bur_colour, 'FaceAlpha', 0.85, 'EdgeColor', 'none', ...
        'DisplayName', 'Synthetic buried');

    for cc = 1:n_cases

        c = figure_data.cases(cc);
        y_base = (n_cases - cc) .* (row_height + row_gap);
        row_top = y_base + row_height;

        ts_data = double(c.driver.time_series.data);
        valid = all(isfinite(ts_data), 2);
        ts_data = ts_data(valid, :);
        [~, idx] = sort(ts_data(:,1), 'ascend');
        ts_data = ts_data(idx, :);

        x = ts_data(:,1) ./ 1000;
        y = ts_data(:,2);

        start_ka = c.truth.params.start_time_ka;
        max_start_ka = max(max_start_ka, start_ka);
        keep = x <= start_ka;
        x = x(keep);
        y = y(keep);

        if isempty(x)
            x = c.truth.history.time ./ 1000;
            y = c.truth.history.values;
        end

        y_norm = normalize_to_unit(y);
        y_plot = y_base + 0.15 .* row_height + 0.65 .* row_height .* y_norm;

        plot(ax, x, y_plot, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.05, ...
            'HandleVisibility', 'off');

        idx_sel = c.selection.indices;

        q = accepted_threshold_interval_for_plot(c, y);
        q = q(:);
        if numel(q) >= 2 && isfinite(q(1)) && isfinite(q(2))
            q = sort(q(1:2));
            y_exact1 = y_base + 0.15 .* row_height + 0.65 .* row_height .* q(1);
            y_exact2 = y_base + 0.15 .* row_height + 0.65 .* row_height .* q(2);

            row_low = y_base + 0.15 .* row_height;
            row_high = y_base + 0.80 .* row_height;
            min_display_height = 0.035 .* row_height;
            y1 = y_exact1;
            y2 = y_exact2;
            if (y2 - y1) < min_display_height
                y_mid = 0.5 .* (y_exact1 + y_exact2);
                y1 = max(row_low, y_mid - 0.5 .* min_display_height);
                y2 = min(row_high, y_mid + 0.5 .* min_display_height);
                if (y2 - y1) < min_display_height
                    if y1 <= row_low + eps
                        y2 = min(row_high, y1 + min_display_height);
                    else
                        y1 = max(row_low, y2 - min_display_height);
                    end
                end
            end

            patch(ax, [0 start_ka start_ka 0], [y1 y1 y2 y2], colours(cc,:), ...
                'FaceAlpha', 0.22, 'EdgeColor', 'none', 'LineStyle', 'none', ...
                'HandleVisibility', 'off');
        end

        thr_frac_plot = threshold_fraction_for_plot(c.truth.history, y, c.truth.params.threshold_frac);
        y_thr = y_base + 0.15 .* row_height + 0.65 .* row_height .* thr_frac_plot;
        plot(ax, [0 start_ka], [y_thr y_thr], '--', ...
            'Color', c_truth, 'LineWidth', 1.2, 'HandleVisibility', 'off');

        bar_y = y_base + 0.02 .* row_height;
        bar_h = 0.07 .* row_height;
        plot_exposure_burial_bar_scaled(ax, c.truth.history, bar_y, bar_h, ...
            exp_colour, bur_colour, 'off');

        text(ax, 0.6, row_top - 0.06 .* row_height, c.label, ...
            'FontSize', font_size, 'FontWeight', 'bold', ...
            'Color', colours(cc,:), 'VerticalAlignment', 'top');

    end

    xlabel(ax, 'Time (ka)', 'FontSize', label_font_size);
    ylabel(ax, {'Normalised driver and', 'exposure/burial state'}, 'FontSize', label_font_size);

    xlim(ax, [0 max_start_ka]);
    ylim(ax, [-0.04, n_cases .* (row_height + row_gap) - row_gap + 0.05]);
    set(ax, 'YTick', [], 'FontSize', font_size, 'Box', 'on', 'Layer', 'top');
    grid(ax, 'on');

    legend(ax, [h_driver h_interval h_truth h_exp h_bur], 'Location', 'eastoutside', ...
        'FontSize', legend_font_size, 'Box', 'off');

end

function plot_threshold_by_driver_panel(ax, figure_data, colours, c_truth, font_size, label_font_size, legend_font_size)

    axes(ax);
    hold(ax, 'on');

    n_cases = numel(figure_data.cases);
    y_plot = n_cases:-1:1;

    for cc = 1:n_cases
        c = figure_data.cases(cc);
        vals = c.history_metrics.threshold_frac(c.selection.indices);
        vals = vals(isfinite(vals));

        if isempty(vals)
            continue
        end

        yy = y_plot(cc) + (rand(size(vals)) - 0.5) .* 0.16;
        scatter(ax, vals, yy, 12, colours(cc,:), 'filled', ...
            'MarkerFaceAlpha', 0.22, 'MarkerEdgeAlpha', 0.15);

        q = percentile_local(vals, [5 50 95]);
        plot(ax, [q(1) q(3)], [y_plot(cc) y_plot(cc)], '-', ...
            'Color', colours(cc,:), 'LineWidth', 3);
        plot(ax, q(2), y_plot(cc), 'o', 'MarkerFaceColor', colours(cc,:), ...
            'MarkerEdgeColor', 'k', 'MarkerSize', 6);

        plot(ax, c.truth.params.threshold_frac, y_plot(cc), 'p', ...
            'MarkerFaceColor', c_truth, 'MarkerEdgeColor', 'w', ...
            'MarkerSize', 9, 'LineWidth', 0.8);
    end

    xlim(ax, [0.2 0.6]);
    ylim(ax, [0.45 n_cases+0.55]);
    set(ax, 'YTick', 1:n_cases, ...
        'YTickLabel', repmat({''}, 1, n_cases), ...
        'FontSize', font_size, 'Box', 'on', 'Layer', 'top');
    grid(ax, 'on');

    label_x = -0.055;
    for cc = 1:n_cases
        lbl = panel_b_label(figure_data.cases(cc).label);
        text(ax, label_x, y_plot(cc), lbl, ...
            'Units', 'data', 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'middle', 'FontSize', label_font_size, ...
            'Interpreter', 'tex', 'Clipping', 'off');
    end

    xlabel(ax, 'Accepted threshold fraction', 'FontSize', label_font_size);

    h_int = plot(ax, NaN, NaN, '-', 'Color', colours(1,:), 'LineWidth', 3, ...
        'DisplayName', '5-95% + median');
    h_truth = plot(ax, NaN, NaN, 'p', 'MarkerFaceColor', c_truth, ...
        'MarkerEdgeColor', 'w', 'MarkerSize', 9, 'DisplayName', 'Synthetic truth');
    legend(ax, [h_int h_truth], 'Location', 'best', 'FontSize', legend_font_size, 'Box', 'off');

end

function lbl = panel_b_label(label_text)

    lbl = label_text;
    if strcmp(label_text, 'Atmospheric temperature')
        lbl = {'Atmospheric', 'temperature'};
    end

end

function plot_history_metric_by_driver_panel(ax, figure_data, colours, c_truth, font_size, label_font_size, legend_font_size)

    axes(ax);
    hold(ax, 'on');

    n_cases = numel(figure_data.cases);

    max_mean_dur = 1;
    all_x = [];
    all_y = [];
    all_mean_duration = [];
    for cc = 1:n_cases
        metric = figure_data.cases(cc).history_metrics;
        idx = figure_data.cases(cc).selection.indices;
        all_mean_duration = [all_mean_duration, metric.mean_exposure_duration_ka(idx)];
        all_x = [all_x, metric.n_exposure_periods(idx)];
        all_y = [all_y, metric.exposure_burial_ratio(idx)];
    end
    finite_mean_duration = all_mean_duration(isfinite(all_mean_duration));
    if ~isempty(finite_mean_duration)
        max_mean_dur = max([1, finite_mean_duration]);
    end

    h = gobjects(1, n_cases);
    for cc = 1:n_cases
        c = figure_data.cases(cc);
        metric = c.history_metrics;
        idx = c.selection.indices;

        x = metric.n_exposure_periods(idx);
        y = metric.exposure_burial_ratio(idx);
        s = 20 + 90 .* min(metric.mean_exposure_duration_ka(idx) ./ max_mean_dur, 1);

        valid = isfinite(x) & isfinite(y) & isfinite(s);
        h(cc) = scatter(ax, x(valid), y(valid), s(valid), colours(cc,:), 'filled', ...
            'MarkerFaceAlpha', 0.24, 'MarkerEdgeAlpha', 0.14, ...
            'DisplayName', c.label);

        truth = c.truth.metrics;
        plot(ax, truth.n_exposure_periods, truth.exposure_burial_ratio, 'p', ...
            'MarkerFaceColor', colours(cc,:), 'MarkerEdgeColor', c_truth, ...
            'MarkerSize', 11, 'LineWidth', 0.9, 'HandleVisibility', 'off');
    end

    h_truth = plot(ax, NaN, NaN, 'p', 'MarkerFaceColor', [0.75 0.75 0.75], ...
        'MarkerEdgeColor', c_truth, 'MarkerSize', 11, 'LineWidth', 0.9, ...
        'DisplayName', 'Synthetic truth');

    xlabel(ax, 'Number of exposure periods', 'FontSize', label_font_size);
    ylabel(ax, 'Exposure / burial time ratio', 'FontSize', label_font_size);

    set(ax, 'FontSize', font_size, 'Box', 'on', 'Layer', 'top');
    grid(ax, 'on');

    finite_x = all_x(isfinite(all_x));
    finite_y = all_y(isfinite(all_y));
    if ~isempty(finite_x)
        xlim(ax, [max(0, min(finite_x)-0.8), max(finite_x)+0.8]);
    end
    if ~isempty(finite_y)
        ylim(ax, [0 max(finite_y) .* 1.12]);
    end

    legend(ax, [h(:); h_truth], 'Location', 'best', 'FontSize', legend_font_size, 'Box', 'off');


end

function specs = define_timeseries_driver_specs(model_time_ka)

    if nargin < 1 || isempty(model_time_ka)
        model_time_ka = 500;
    end

    template = struct( ...
        'key', '', ...
        'label', '', ...
        'file', '', ...
        'fallback_type', '', ...
        'data_use', 'normal', ...
        'truth_start_ka', model_time_ka, ...
        'default_threshold_frac', 0.5, ...
        'target_n_exposure_periods', 3, ...
        'target_exposure_burial_ratio', 0.25, ...
        'frac_buried', 0.08, ...
        'frac_buried_bnds', [0 0.20], ...
        'fit_threshold_half_width', 0.25, ...
        'fit_start_minus_ka', 20, ...
        'fit_start_plus_ka', 5);

    specs = repmat(template, 1, 3);

    specs(1).key = 'ice_volume';
    specs(1).label = 'Ice volume';
    specs(1).file = 'PD09_ice_vol.mat';
    specs(1).fallback_type = 'glacial';
    specs(1).data_use = 'opposite';
    specs(1).default_threshold_frac = 0.48;
    specs(1).target_n_exposure_periods = 2;
    specs(1).target_exposure_burial_ratio = 0.20;
    specs(1).frac_buried = 0.08;

    specs(2).key = 'isotope_stack';
    specs(2).label = 'Benthic δ^{18}O';
    specs(2).file = 'LR04_stack.mat';
    specs(2).fallback_type = 'stepped';
    specs(2).data_use = 'opposite';
    specs(2).default_threshold_frac = 0.52;
    specs(2).target_n_exposure_periods = 4;
    specs(2).target_exposure_burial_ratio = 0.28;
    specs(2).frac_buried = 0.06;

    specs(3).key = 'temperature';
    specs(3).label = 'Atmospheric temperature';
    specs(3).file = 'EDC_atm_temp.mat';
    specs(3).fallback_type = 'high_frequency';
    specs(3).data_use = 'normal';
    specs(3).default_threshold_frac = 0.44;
    specs(3).target_n_exposure_periods = 6;
    specs(3).target_exposure_burial_ratio = 0.22;
    specs(3).frac_buried = 0.10;

end

function c = init_empty_case_struct()

    c = struct();
    c.key = '';
    c.label = '';
    c.driver_file_used = '';
    c.driver = struct();
    c.data_use = '';
    c.model_inputs = struct();
    c.mc_inputs = struct();
    c.truth = struct();
    c.synthetic = struct();
    c.bestfits_core = struct();
    c.bestfits_transect = struct();
    c.bestfits_combined = struct();
    c.history_metrics = struct();
    c.selection = struct();
    c.products = struct();

end

function colours = driver_colours()

    colours = [ ...
        0.50 0.25 0.68; ...  % purple: ice volume
        0.00 0.55 0.55; ...  % teal: benthic δ18O
        0.18 0.58 0.31; ...  % green: atmospheric temperature
        0.62 0.36 0.15];

end

function truth_params = choose_truth_params_for_driver(driver, model_interval, spec, truth_start_ka)

    search_fracs = linspace(0.15, 0.85, 71);
    best_score = Inf;
    best_frac = spec.default_threshold_frac;
    best_metrics = [];

    for ii = 1:numel(search_fracs)
        f = search_fracs(ii);
        try
            h = time_series_logical(driver.time_series, f, truth_start_ka .* 1000, ...
                driver.data_use, model_interval, spec.frac_buried);
            m = summarise_timeseries_history(h);

            if ~isfinite(m.exposure_burial_ratio) || m.exposure_time_ka <= 0 || m.burial_time_ka <= 0
                continue
            end

            score_n = abs(m.n_exposure_periods - spec.target_n_exposure_periods) ./ ...
                max(spec.target_n_exposure_periods, 1);

            score_r = abs(log(max(m.exposure_burial_ratio, 1e-6) ./ ...
                max(spec.target_exposure_burial_ratio, 1e-6)));

            short_penalty = 0;
            if isfinite(m.mean_exposure_duration_ka) && m.mean_exposure_duration_ka < 1
                short_penalty = 0.5;
            end

            score = score_n + 0.35 .* score_r + short_penalty;

            if score < best_score
                best_score = score;
                best_frac = f;
                best_metrics = m;
            end
        catch
        end
    end

    if isempty(best_metrics)
        best_frac = spec.default_threshold_frac;
    end

    truth_params = struct();
    truth_params.threshold_frac = best_frac;
    truth_params.start_time_ka = truth_start_ka;
    truth_params.frac_buried = spec.frac_buried;

end

function [driver, driver_file_used] = load_timeseries_driver_for_spec(spec)

    names = {spec.file};

    [~,~,ext] = fileparts(spec.file);
    if isempty(ext)
        names{end+1} = [spec.file '.mat'];
    end

    candidates = {};
    folders = {'', 'TimeSeries_datasets', 'Timeseries_datasets', 'TimeSeries', 'Drivers', 'Data'};

    for ii = 1:numel(names)
        for jj = 1:numel(folders)
            if isempty(folders{jj})
                candidates{end+1} = names{ii};
            else
                candidates{end+1} = fullfile(folders{jj}, names{ii});
            end
        end
    end

    for ii = 1:numel(candidates)
        if exist(candidates{ii}, 'file') == 2
            loaded = load(candidates{ii});
            if isfield(loaded, 'time_series')
                driver.time_series = loaded.time_series;
                driver_file_used = candidates{ii};
                fprintf('Loaded TimeSeries driver:\n  %s\n', candidates{ii});
                return
            else
                error('Driver file exists but does not contain a structure named time_series: %s', candidates{ii});
            end
        end
    end

    warning('Could not find driver file "%s". Using local fallback driver "%s".', ...
        spec.file, spec.fallback_type);
    driver.time_series = make_fallback_timeseries_driver(spec.fallback_type, spec.label, spec.truth_start_ka);
    driver_file_used = ['local fallback: ' spec.fallback_type];

end

function q = accepted_threshold_interval_for_plot(c, displayed_driver_values)

    idx_sel = c.selection.indices;
    q = [NaN NaN];

    if isempty(idx_sel)
        return
    end

    if isfield(c, 'history_metrics') && isfield(c.history_metrics, 'threshold_value')
        vals = c.history_metrics.threshold_value(idx_sel);
        vals = vals(isfinite(vals));
        if ~isempty(vals)
            qv = percentile_local(vals, [5 95]);
            q_candidate = threshold_values_to_plot_fraction(qv, displayed_driver_values);
            if all(isfinite(q_candidate))
                q = sort(min(max(q_candidate(:)', 0), 1));
                return
            end
        end
    end

    if isfield(c, 'history_metrics') && isfield(c.history_metrics, 'threshold_frac')
        vals = c.history_metrics.threshold_frac(idx_sel);
        vals = vals(isfinite(vals));
        if ~isempty(vals)
            q = percentile_local(vals, [5 95]);
            q = sort(min(max(q(:)', 0), 1));
        end
    end

end

function f = threshold_fraction_for_plot(history, displayed_driver_values, fallback_frac)

    f = fallback_frac;

    if isfield(history, 'threshold')
        threshold_value = double(history.threshold);
        if isscalar(threshold_value) && isfinite(threshold_value)
            f_candidate = threshold_values_to_plot_fraction(threshold_value, displayed_driver_values);
            if isfinite(f_candidate)
                f = f_candidate;
            end
        end
    end

    if ~isfinite(f)
        f = fallback_frac;
    end

    f = min(max(f, 0), 1);

end

function f = threshold_values_to_plot_fraction(values, displayed_driver_values)

    values = double(values);
    y = double(displayed_driver_values(:));
    y = y(isfinite(y));

    if isempty(y)
        f = NaN(size(values));
        return
    end

    mn = min(y);
    mx = max(y);

    if ~isfinite(mn) || ~isfinite(mx) || mx <= mn
        f = NaN(size(values));
    else
        f = (values - mn) ./ (mx - mn);
    end

end

function plot_exposure_burial_bar_scaled(ax, history, bar_y, bar_h, exp_colour, bur_colour, visibility)

    [x0, x1, is_exposed] = history_intervals_ka(history);

    if isempty(x0)
        return
    end

    for ii = 1:numel(is_exposed)

        if ~(isfinite(x0(ii)) && isfinite(x1(ii))) || x1(ii) <= x0(ii)
            continue
        end

        if is_exposed(ii)
            c = exp_colour;
        else
            c = bur_colour;
        end

        patch(ax, [x0(ii) x1(ii) x1(ii) x0(ii)], ...
            [bar_y bar_y bar_y+bar_h bar_y+bar_h], c, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.85, 'HandleVisibility', visibility);
    end

end

function [x0, x1, is_exposed] = history_intervals_ka(history)

    if isfield(history, 'reduced_logical') && isfield(history, 'reduced_interval_time')

        is_exposed = logical(history.reduced_logical(:)');
        dt = double(history.reduced_interval_time(:)') ./ 1000;

        valid = isfinite(dt) & dt > 0 & isfinite(double(is_exposed));
        is_exposed = is_exposed(valid);
        dt = dt(valid);

        if isempty(dt)
            x0 = [];
            x1 = [];
            is_exposed = [];
            return
        end

        if isfield(history, 'reduced_time') && numel(history.reduced_time) >= numel(valid)
            rt_all = double(history.reduced_time(:)') ./ 1000;
            rt = rt_all(valid);

            x1 = rt;
            x0 = max(0, rt - dt);
        else
            x0 = [0 cumsum(dt(1:end-1))];
            x1 = cumsum(dt);
        end

        [x0, x1, is_exposed] = reduce_adjacent_intervals(x0, x1, is_exposed);
        return
    end

    logical_field_candidates = {'is_exposed', 'exposed', ...
        'exposure_logical', 'exposed_or_not', 'model_logical', 'logical'};

    if isfield(history, 'time')
        t = double(history.time(:)) ./ 1000;
        state = [];

        for jj = 1:numel(logical_field_candidates)
            f = logical_field_candidates{jj};
            if isfield(history, f)
                v = history.(f);
                if numel(v) == numel(t)
                    state = logical(v(:));
                    break
                end
            end
        end

        if ~isempty(state) && numel(t) > 1
            [t, ord] = sort(t, 'ascend');
            state = state(ord);

            dt = median(diff(t));
            if ~isfinite(dt) || dt <= 0
                dt = 1;
            end

            edges0 = t(:)';
            edges1 = [t(2:end); t(end)+dt]';
            state = state(:)';

            [x0, x1, is_exposed] = reduce_adjacent_intervals(edges0, edges1, state);
            return
        end
    end

    x0 = [];
    x1 = [];
    is_exposed = [];

end

function [rx0, rx1, rstate] = reduce_adjacent_intervals(x0, x1, state)

    x0 = x0(:)';
    x1 = x1(:)';
    state = logical(state(:)');

    valid = isfinite(x0) & isfinite(x1) & x1 > x0;
    x0 = x0(valid);
    x1 = x1(valid);
    state = state(valid);

    if isempty(x0)
        rx0 = [];
        rx1 = [];
        rstate = [];
        return
    end

    [x0, ord] = sort(x0, 'ascend');
    x1 = x1(ord);
    state = state(ord);

    rx0 = x0(1);
    rx1 = x1(1);
    rstate = state(1);

    for ii = 2:numel(state)
        if state(ii) == rstate(end) && abs(x0(ii) - rx1(end)) < 1e-9
            rx1(end) = x1(ii);
        else
            rx0(end+1) = x0(ii);
            rx1(end+1) = x1(ii);
            rstate(end+1) = state(ii);
        end
    end

end

function products = build_timeseries_driver_products(history_metrics, selection)

    idx = selection.indices;

    products.threshold_value_q = percentile_local(history_metrics.threshold_value(idx), [5 50 95]);
    products.threshold_frac_q = percentile_local(history_metrics.threshold_frac(idx), [5 50 95]);
    products.n_exposure_periods_q = percentile_local(history_metrics.n_exposure_periods(idx), [5 50 95]);
    products.exposure_burial_ratio_q = percentile_local(history_metrics.exposure_burial_ratio(idx), [5 50 95]);
    products.mean_exposure_duration_ka_q = percentile_local(history_metrics.mean_exposure_duration_ka(idx), [5 50 95]);

end

function metrics = build_all_timeseries_history_metrics(driver, mc_inputs, model_interval)

    n = numel(mc_inputs.rand_threshold_frac);

    metrics.threshold_frac = NaN(1,n);
    metrics.threshold_value = NaN(1,n);
    metrics.start_time_ka = NaN(1,n);
    metrics.frac_buried = NaN(1,n);
    metrics.n_exposure_periods = NaN(1,n);
    metrics.exposure_time_ka = NaN(1,n);
    metrics.burial_time_ka = NaN(1,n);
    metrics.exposure_burial_ratio = NaN(1,n);
    metrics.mean_exposure_duration_ka = NaN(1,n);
    metrics.max_exposure_duration_ka = NaN(1,n);

    for ii = 1:n
        threshold_frac = mc_inputs.rand_threshold_frac(ii);
        start_time_ka = mc_inputs.rand_start_t(ii);

        if isfield(mc_inputs, 'rand_frac_buried') && ~isempty(mc_inputs.rand_frac_buried)
            frac_buried = mc_inputs.rand_frac_buried(ii);
        else
            frac_buried = 0;
        end

        h = time_series_logical(driver.time_series, threshold_frac, ...
            start_time_ka .* 1000, driver.data_use, model_interval, frac_buried);

        m = summarise_timeseries_history(h);

        metrics.threshold_frac(ii) = threshold_frac;
        metrics.threshold_value(ii) = h.threshold;
        metrics.start_time_ka(ii) = start_time_ka;
        metrics.frac_buried(ii) = frac_buried;
        metrics.n_exposure_periods(ii) = m.n_exposure_periods;
        metrics.exposure_time_ka(ii) = m.exposure_time_ka;
        metrics.burial_time_ka(ii) = m.burial_time_ka;
        metrics.exposure_burial_ratio(ii) = m.exposure_burial_ratio;
        metrics.mean_exposure_duration_ka(ii) = m.mean_exposure_duration_ka;
        metrics.max_exposure_duration_ka(ii) = m.max_exposure_duration_ka;
    end

end

function metrics = summarise_timeseries_history(history)

    is_exposed = logical(history.reduced_logical);
    dt = history.reduced_interval_time;

    valid = dt > 0;
    is_exposed = is_exposed(valid);
    dt = dt(valid);

    exposure_durations = dt(is_exposed) ./ 1000;
    burial_durations = dt(~is_exposed) ./ 1000;

    metrics.n_exposure_periods = numel(exposure_durations);
    metrics.exposure_time_ka = sum(exposure_durations);
    metrics.burial_time_ka = sum(burial_durations);

    if metrics.burial_time_ka > 0
        metrics.exposure_burial_ratio = metrics.exposure_time_ka ./ metrics.burial_time_ka;
    else
        metrics.exposure_burial_ratio = NaN;
    end

    if ~isempty(exposure_durations)
        metrics.mean_exposure_duration_ka = mean(exposure_durations);
        metrics.max_exposure_duration_ka = max(exposure_durations);
    else
        metrics.mean_exposure_duration_ka = NaN;
        metrics.max_exposure_duration_ka = NaN;
    end

end

function sel = select_one_timeseries_set(bestfits, n, min_keep, max_keep, label)

    [accepted, accepted_name] = get_preferred_acceptance_mask(bestfits, n);

    score = get_preferred_score(bestfits, n);
    valid_score = isfinite(score);

    if sum(accepted) >= min_keep
        idx = find(accepted);
        [~, ord] = sort(score(idx), 'ascend');
        idx = idx(ord);
        if numel(idx) > max_keep
            idx = idx(1:max_keep);
        end
        sel.description = sprintf('%s accepted scenarios using %s (n = %d).', label, accepted_name, numel(idx));
        sel.mode = accepted_name;
    else
        idx_valid = find(valid_score);
        [~, ord] = sort(score(idx_valid), 'ascend');
        if isempty(idx_valid)
            idx = 1:min(max_keep, n);
            sel.description = sprintf('%s fallback first scenarios because no finite misfit score was found (n = %d).', ...
                label, numel(idx));
            sel.mode = 'fallback_first_scenarios';
        else
            n_keep = min(max_keep, max(min_keep, ceil(0.15 .* n)));
            n_keep = min(n_keep, numel(idx_valid));
            idx = idx_valid(ord(1:n_keep));
            sel.description = sprintf('%s top-ranked scenarios by misfit because %s was sparse (n = %d).', ...
                label, accepted_name, numel(idx));
            sel.mode = 'top_ranked_by_misfit';
        end
    end

    sel.indices = idx(:)';
    sel.score = score(sel.indices);
    sel.accepted_mask = accepted(:)';
    sel.acceptance_field = accepted_name;

end

function [mask, field_name] = get_preferred_acceptance_mask(bestfits, n)

    candidates = {'accepted_all','accepted_1014','consistent_1014','consistent_N14','consistent_N10'};
    mask = false(1,n);
    field_name = 'no accepted/consistent field';

    for ii = 1:numel(candidates)
        f = candidates{ii};
        if isfield(bestfits, f)
            val = logical(bestfits.(f));
            if numel(val) == n
                mask = val(:)';
                field_name = f;
                return
            end
        end
    end

end

function score = get_preferred_score(bestfits, n)

    candidates = {'rchi2_all','rChi2_all','rChi2_1014','rchi2_1014','chi2_all','chi2_1014','misfit_1014','misfit_14','misfit_10'};

    score = NaN(1,n);

    for ii = 1:numel(candidates)
        f = candidates{ii};
        if isfield(bestfits, f)
            val = double(bestfits.(f));
            if numel(val) == n
                score = val(:)';
                return
            end
        end
    end

    if isfield(bestfits, 'misfit_10') && isfield(bestfits, 'misfit_14')
        vals = [double(bestfits.misfit_10(:)), double(bestfits.misfit_14(:))];
        score = mean_omitnan_rows(vals)';
    end

end

function combined = combine_timeseries_core_transect_results(core, transect)

    combined = struct();

    if isfield(core, 'misfit_1014')
        n = numel(core.misfit_1014);
    else
        n = numel(get_preferred_score(core, numel(core.threshold_frac)));
    end

    fields_to_copy = {'threshold_frac','threshold','start_time_ka','start_time_yr', ...
        'start_time_ka_rounded','start_time_yr_rounded','time_exposed','time_buried'};

    for ii = 1:numel(fields_to_copy)
        f = fields_to_copy{ii};
        if isfield(core, f)
            combined.(f) = core.(f);
        elseif isfield(transect, f)
            combined.(f) = transect.(f);
        end
    end

    suffixes = {'10','14','26','1014','1026'};
    for ss = 1:numel(suffixes)
        suffix = suffixes{ss};
        mf = ['misfit_' suffix];
        if isfield(core, mf) && isfield(transect, mf)
            core_val = core.(mf);
            transect_val = transect.(mf);
            combined.(mf) = mean_omitnan_rows([core_val(:), transect_val(:)])';
        elseif isfield(core, mf)
            combined.(mf) = core.(mf);
        elseif isfield(transect, mf)
            combined.(mf) = transect.(mf);
        end

        cf = ['consistent_N' suffix];
        if strcmp(suffix, '1014') || strcmp(suffix, '1026')
            cf = ['consistent_' suffix];
        end

        if isfield(core, cf) && isfield(transect, cf)
            core_val = logical(core.(cf));
            transect_val = logical(transect.(cf));
            combined.(cf) = core_val & transect_val;
        elseif isfield(core, cf)
            combined.(cf) = logical(core.(cf));
        elseif isfield(transect, cf)
            combined.(cf) = logical(transect.(cf));
        end
    end

    accepted_fields = {'accepted_all','accepted_1014','accepted_10','accepted_14','accepted_26', ...
        'consistent_1014','consistent_N10','consistent_N14','consistent_N26'};

    for ii = 1:numel(accepted_fields)
        f = accepted_fields{ii};
        if isfield(core, f) && isfield(transect, f)
            combined.(f) = logical(core.(f)) & logical(transect.(f));
        elseif isfield(core, f)
            combined.(f) = logical(core.(f));
        elseif isfield(transect, f)
            combined.(f) = logical(transect.(f));
        end
    end

    score_core = get_preferred_score(core, n);
    score_transect = get_preferred_score(transect, n);
    combined.score_core = score_core;
    combined.score_transect = score_transect;
    combined.score_combined = mean_omitnan_rows([score_core(:), score_transect(:)])';

    if ~isfield(combined, 'misfit_1014')
        combined.misfit_1014 = combined.score_combined;
    end

    combined.data_type = 'core_transect';

end

function mc_inputs = make_mc_ready_timeseries_inputs(model_inputs, n_iterations)

    mc_inputs = model_inputs;

    mc_inputs.rand_threshold_frac = rand_between_local( ...
        model_inputs.threshold_frac_bnds(1), model_inputs.threshold_frac_bnds(2), n_iterations);

    mc_inputs.rand_start_t = rand_between_local( ...
        model_inputs.start_time_bnds(1), model_inputs.start_time_bnds(2), n_iterations);

    if isfield(model_inputs, 'frac_buried_bnds') && ~isempty(model_inputs.frac_buried_bnds)
        mc_inputs.rand_frac_buried = rand_between_local( ...
            model_inputs.frac_buried_bnds(1), model_inputs.frac_buried_bnds(2), n_iterations);
    end

    if isfield(model_inputs, 'snow_depth_bnds') && ~isempty(model_inputs.snow_depth_bnds)
        mc_inputs.rand_snow_depth = rand_between_local( ...
            model_inputs.snow_depth_bnds(1), model_inputs.snow_depth_bnds(2), n_iterations);
    end

    if isfield(model_inputs, 'subaerial_erosion_bnds') && ~isempty(model_inputs.subaerial_erosion_bnds)
        mc_inputs.rand_subaerial_ero = rand_between_local( ...
            model_inputs.subaerial_erosion_bnds(1), model_inputs.subaerial_erosion_bnds(2), n_iterations);
    end

    if isfield(model_inputs, 'subglacial_erosion_bnds') && ~isempty(model_inputs.subglacial_erosion_bnds)
        mc_inputs.rand_subglacial_ero = rand_between_local( ...
            model_inputs.subglacial_erosion_bnds(1), model_inputs.subglacial_erosion_bnds(2), n_iterations);
    end

    mc_inputs.fm_options = make_timeseries_fm_options(model_inputs);

end

function truth_inputs = make_truth_inputs_timeseries(model_inputs, truth_params)

    truth_inputs = model_inputs;
    truth_inputs.rand_threshold_frac = truth_params.threshold_frac;
    truth_inputs.rand_start_t = truth_params.start_time_ka;
    truth_inputs.rand_frac_buried = truth_params.frac_buried;
    truth_inputs.suppress_progress = true;
    truth_inputs.fm_options = make_timeseries_fm_options(model_inputs);

end

function fm_options = make_timeseries_fm_options(model_inputs)

    fm_options = struct();

    if isfield(model_inputs, 'time_dependent_scaling') && ~isempty(model_inputs.time_dependent_scaling)
        fm_options.time_dependent_scaling = logical(model_inputs.time_dependent_scaling);
    else
        fm_options.time_dependent_scaling = false;
    end

    if isfield(model_inputs, 'time_dependent_cover') && ~isempty(model_inputs.time_dependent_cover)
        fm_options.time_dependent_cover = logical(model_inputs.time_dependent_cover);
    else
        fm_options.time_dependent_cover = false;
    end

    if isfield(model_inputs, 'time_dependent_erosion') && ~isempty(model_inputs.time_dependent_erosion)
        fm_options.time_dependent_erosion = logical(model_inputs.time_dependent_erosion);
    else
        fm_options.time_dependent_erosion = false;
    end

    fm_options.use_full_intervals = fm_options.time_dependent_scaling || ...
        fm_options.time_dependent_cover || fm_options.time_dependent_erosion;

    fm_options.initial_inventory_mode = 'zero';

end

function data_out = replace_measurements_from_timeseries_prediction(data_in, truth_result, rel_unc, noise_scale, data_label)

    data_out = data_in;

    pred_fields = {'predN_10','predN_14','predN_26'};
    N_fields = {'N10','N14','N26'};
    dN_fields = {'dN10','dN14','dN26'};
    rel_fields = {'Be10','C14','Al26'};

    for jj = 1:numel(pred_fields)
        pf = pred_fields{jj};
        if ~isfield(truth_result, pf)
            continue
        end

        pred = truth_result.(pf);
        if size(pred, 1) > 1
            pred = pred(1,:);
        end

        for ii = 1:numel(data_out)
            if ii > numel(pred) || ~isfinite(pred(ii)) || pred(ii) <= 0
                continue
            end

            if ~isfield(data_out{ii}, N_fields{jj}) || ~isfield(data_out{ii}, dN_fields{jj})
                continue
            end

            rel = rel_unc.(rel_fields{jj});
            noisy_val = pred(ii) .* (1 + noise_scale .* rel .* randn);
            noisy_val = max(noisy_val, pred(ii) .* 0.02);

            data_out{ii}.(N_fields{jj}) = noisy_val;
            data_out{ii}.(dN_fields{jj}) = max(abs(noisy_val) .* rel, max(abs(pred(ii)) .* rel .* 0.2, 1));

        end
    end

    fprintf('  Synthetic %s data updated from TimeSeries truth predictions.\n', data_label);

end

function tbl = build_synthetic_observation_table_timeseries(synthetic_model_data, truth_core, truth_transect)

    rows = {};
    rows = append_prediction_rows(rows, 'core', synthetic_model_data.core, truth_core);
    rows = append_prediction_rows(rows, 'transect', synthetic_model_data.transect, truth_transect);

    if isempty(rows)
        tbl = cell2table(cell(0,6), 'VariableNames', ...
            {'data_type','sample_index','nuclide','measured','uncertainty','truth_prediction'});
    else
        tbl = cell2table(rows, 'VariableNames', ...
            {'data_type','sample_index','nuclide','measured','uncertainty','truth_prediction'});
    end

end

function rows = append_prediction_rows(rows, data_type, data, truth_result)

    pred_fields = {'predN_10','predN_14','predN_26'};
    N_fields = {'N10','N14','N26'};
    dN_fields = {'dN10','dN14','dN26'};
    nuclide_names = {'10Be','14C','26Al'};

    for jj = 1:numel(pred_fields)
        if ~isfield(truth_result, pred_fields{jj})
            continue
        end
        pred = truth_result.(pred_fields{jj});
        if size(pred,1) > 1
            pred = pred(1,:);
        end

        for ii = 1:numel(data)
            if ii <= numel(pred) && isfinite(pred(ii)) && ...
                    isfield(data{ii}, N_fields{jj}) && isfield(data{ii}, dN_fields{jj})
                rows(end+1, :) = {data_type, ii, nuclide_names{jj}, ...
                    data{ii}.(N_fields{jj}), data{ii}.(dN_fields{jj}), pred(ii)};
            end
        end
    end

end

function time_series = make_fallback_timeseries_driver(kind, label, model_time_ka)

    if nargin < 3 || isempty(model_time_ka)
        model_time_ka = 500;
    end

    t_ka = (0:1:model_time_ka)';

    switch lower(kind)
        case 'glacial'
            value = 0.45 + 0.35 .* (1 - exp(-((t_ka-12)./9).^2)) + ...
                0.10 .* sin(2*pi.*(t_ka+5)./100) + 0.001 .* t_ka;
            unit = 'index';

        case 'stepped'
            value = 0.55 + 0.14 .* sin(2*pi.*t_ka./41) + ...
                0.07 .* sin(2*pi.*(t_ka+8)./23);
            value(t_ka > 70 & t_ka < 95) = value(t_ka > 70 & t_ka < 95) + 0.12;
            value(t_ka > 18 & t_ka < 32) = value(t_ka > 18 & t_ka < 32) - 0.10;
            unit = 'index';

        case 'high_frequency'
            value = 0.50 + 0.18 .* sin(2*pi.*(t_ka-4)./31) + ...
                0.10 .* sin(2*pi.*(t_ka+2)./12) + ...
                0.04 .* sin(2*pi.*t_ka./6);
            value = smoothdata_local(value, 2);
            unit = 'index';

        otherwise
            value = 0.55 + 0.22 .* sin(2*pi.*(t_ka-8)./42) + ...
                0.12 .* sin(2*pi.*(t_ka+5)./23) + 0.0015 .* t_ka;
            value = smoothdata_local(value, 3);
            unit = 'index';
    end

    time_series = struct();
    time_series.data = [t_ka .* 1000, value(:)];
    time_series.name = label;
    time_series.short_name = label;
    time_series.unit = unit;

end

function y = smoothdata_local(x, w)
    y = x;
    for ii = 1:numel(x)
        lo = max(1, ii-w);
        hi = min(numel(x), ii+w);
        y(ii) = mean(x(lo:hi));
    end
end

function data = prepare_data_for_forward_compat(sample_data, nuclides)

    try
        data = prepare_model_data_for_forward(sample_data, nuclides);
    catch
        data = prepare_model_data_for_forward(sample_data);
    end

end

function vals = rand_between_local(a, b, n)
    vals = a + (b - a) .* rand(1, n);
end

function r = clamp_range(r, lo, hi)
    r = [max(lo, min(hi, r(1))), max(lo, min(hi, r(2)))];
    if r(2) < r(1)
        r = fliplr(r);
    end
end

function y = normalize_to_unit(x)

    x = x(:)';
    mn = min(x);
    mx = max(x);
    if ~isfinite(mn) || ~isfinite(mx) || mx <= mn
        y = zeros(size(x));
    else
        y = (x - mn) ./ (mx - mn);
    end

end

function q = percentile_local(x, p)

    x = x(:);
    x = x(isfinite(x));

    if isempty(x)
        q = NaN(size(p));
        return
    end

    x = sort(x);
    p = p(:)' ./ 100;

    if numel(x) == 1
        q = x .* ones(size(p));
        return
    end

    idx = 1 + (numel(x)-1) .* p;
    lo = floor(idx);
    hi = ceil(idx);
    frac = idx - lo;
    q = x(lo) .* (1-frac) + x(hi) .* frac;

end

function m = mean_omitnan_rows(x)

    m = NaN(size(x,1),1);
    for ii = 1:size(x,1)
        row = x(ii,:);
        row = row(isfinite(row));
        if ~isempty(row)
            m(ii) = mean(row);
        end
    end

end

function try_save_figure_data(data_file, figure_data)

    try
        save(data_file, 'figure_data', '-v7.3');
    catch
        warning('Could not save with -v7.3; trying default MAT format.');
        save(data_file, 'figure_data');
    end

end
