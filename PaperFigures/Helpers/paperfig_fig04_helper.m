%% Function to set up and run model for Figure 04
% Demonstration of the iceHIST model suite.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu

function varargout = paperfig_fig04_helper(action, varargin)

switch lower(char(action))
    case 'required_functions'
        varargout{1} = { 'get_data_101426', 'get_pars', 'prepare_model_data_for_forward', 'periods_core', 'var_periods_logical', 'calculate_core_depth_profile', 'param_rand_gen' };
    case 'build'
        [varargout{1:nargout}] = build_figure04_data(varargin{:});
    case 'plot'
        varargout{1} = plot_figure04(varargin{:});
    otherwise
        error('Unknown helper action: %s', action);
end

end


function figure_data = build_figure04_data(data_file, run_options)

    if nargin < 2 || isempty(run_options)
        run_options = struct();
    end
    if ~isfield(run_options, 'MC_iterations') || isempty(run_options.MC_iterations)
        run_options.MC_iterations = 1000;
    end

    fprintf('Building Figure 04 data with DynamicPeriods core Monte Carlo engine...\n');


    scaling_model = 'LSDn';
    rock_density = 2.70;             % g cm^-3
    prod_max_depth_m = 1000;         % m
    production_rates = [];           % use model defaults
    prod_max_depth_gcm2 = prod_max_depth_m .* 100 .* rock_density;
    model_interval = 1000;           % yr

    input_name = fullfile('Measured_datasets', 'exampleCoreData_101426');
    nuclides_to_model = ["10Be", "14C", "26Al"];

    sample_data_raw = get_data_101426(input_name);

    sample_data_with_pars = get_pars(sample_data_raw, scaling_model, ...
        prod_max_depth_gcm2, production_rates);

    core_data_original = prepare_model_data_for_forward(sample_data_with_pars, nuclides_to_model);

    core_data_model = prune_unusable_nuclide_channels(core_data_original, ...
        'depth-profile modelling data');


    truth = struct();
    truth.start_time_ka = 120.0;
    truth.expo_mids_ka = [4 30 64 96];
    truth.period_duration_ka = 8.0;
    truth.mids_type = 'exposure';
    truth.subaerial_erosion_mmka = 18.0;
    truth.subglacial_erosion_mmka = 0.0;

    truth_inputs = base_periods_inputs(rock_density, truth.expo_mids_ka, truth.mids_type);
    truth_inputs.rand_start_t = truth.start_time_ka;
    truth_inputs.rand_expo_duration = truth.period_duration_ka;
    truth_inputs.rand_subaerial_ero = truth.subaerial_erosion_mmka;
    truth_inputs.rand_subglacial_ero = truth.subglacial_erosion_mmka;
    truth_inputs.initial_inventory_mode = 'zero';

    truth_out = periods_core(core_data_model, truth_inputs, model_interval, 1, []);

    truth_history = build_periods_history(truth.start_time_ka, truth.expo_mids_ka, ...
        truth.period_duration_ka, truth.mids_type, model_interval);

    truth.total_exposure_ka = truth_history.time_exposed_ka;
    truth.total_burial_ka = truth_history.time_buried_ka;

    synthetic_options = struct();
    synthetic_options.rel_sigma_10 = 0.06;
    synthetic_options.rel_sigma_14 = 0.08;
    synthetic_options.rel_sigma_26 = 0.07;
    synthetic_options.min_sigma_10 = 1000;
    synthetic_options.min_sigma_14 = 4000;
    synthetic_options.min_sigma_26 = 15000;

    core_data_synthetic = apply_synthetic_measurements(core_data_model, truth_out, synthetic_options);


    n_iterations = run_options.MC_iterations;

    mc_inputs = base_periods_inputs(rock_density, truth.expo_mids_ka, truth.mids_type);
    mc_inputs.acceptance_mode = 'reduced_chi2';
    mc_inputs.reduced_chi2_threshold = 5.0;
    mc_inputs.combine_mode = 'all';

    mc_inputs.rand_start_t = param_rand_gen(90, 140, n_iterations);
    mc_inputs.rand_expo_duration = param_rand_gen(2.0, 12.0, n_iterations);
    mc_inputs.rand_subaerial_ero = param_rand_gen(0, 40, n_iterations);
    mc_inputs.rand_subglacial_ero = zeros(1, n_iterations);

    mc_inputs.initial_inventory_mode = 'zero';

    mc_out = periods_core(core_data_synthetic, mc_inputs, model_interval, n_iterations, []);

    MC_results = struct();
    MC_results.model_type = 'periods';
    MC_results.data_type = 'core';
    MC_results.model_interval = model_interval;
    MC_results.MC_iterations = n_iterations;
    MC_results.core_data = core_data_synthetic;
    MC_results.bestfits_core = mc_out;
    MC_results.model_inputs = mc_inputs;
    MC_results.expo_mids = truth.expo_mids_ka;
    MC_results.mids_type = truth.mids_type;


    selection = select_mc_scenarios(mc_out, n_iterations);

    surface_panel = build_surface_panel_data(core_data_synthetic, truth_out, ...
        mc_out, selection);


    [profile_depth_min, profile_depth_max] = get_core_depth_limits(core_data_synthetic);
    depth_grid_cm = linspace(profile_depth_min, profile_depth_max, 140);

    truth_profile = calculate_core_depth_profile(core_data_model, truth_inputs, ...
        model_interval, depth_grid_cm, ...
        'sample_thickness_cm', 1, ...
        'model_function', @periods_core, ...
        'nuclides', cellstr(nuclides_to_model));

    best_idx = selection.best_idx;
    best_inputs = build_periods_inputs_from_scenario(mc_inputs, mc_out, ...
        best_idx, rock_density, truth.expo_mids_ka, truth.mids_type);

    best_profile = calculate_core_depth_profile(core_data_model, best_inputs, ...
        model_interval, depth_grid_cm, ...
        'sample_thickness_cm', 1, ...
        'model_function', @periods_core, ...
        'nuclides', cellstr(nuclides_to_model));


    mc_params = struct();
    mc_params.start_time_ka = mc_out.start_time_ka;
    mc_params.period_duration_ka = mc_out.expo_duration_ka;
    mc_params.total_exposure_ka = mc_out.time_exposed ./ 1000;
    mc_params.total_burial_ka = mc_out.time_buried ./ 1000;
    mc_params.subaerial_erosion_mmka = mc_inputs.rand_subaerial_ero;

    figure_data = struct();
    figure_data.description = 'Figure 04 DynamicPeriods surface and depth-profile benchmark';
    figure_data.truth = truth;
    figure_data.truth_inputs = truth_inputs;
    figure_data.truth_output = truth_out;
    figure_data.truth_history = truth_history;
    figure_data.truth_profile = truth_profile;
    figure_data.core_data_original = core_data_original;
    figure_data.core_data_model = core_data_model;
    figure_data.core_data_synthetic = core_data_synthetic;
    figure_data.surface_panel = surface_panel;
    figure_data.MC_results = MC_results;
    figure_data.MC_selection = selection;
    figure_data.mc_params = mc_params;
    figure_data.best_inputs = best_inputs;
    figure_data.best_profile = best_profile;
    figure_data.model_interval = model_interval;
    figure_data.nuclides_to_model = nuclides_to_model;
    figure_data.synthetic_options = synthetic_options;

    save(data_file, 'figure_data', '-v7.3');

end

function inputs = base_periods_inputs(rock_density, expo_mids_ka, mids_type)

    inputs = struct();
    inputs.expo_mids = expo_mids_ka;
    inputs.mids_type = mids_type;
    inputs.recent_exp = [];
    inputs.recent_expo_sample = [];

    inputs.density_ice = 0.917;
    inputs.density_snow = 0.270;
    inputs.rock_density = rock_density;
    inputs.core_density = rock_density;
    inputs.suppress_progress = true;

    inputs.initial_inventory_mode = 'zero';

    inputs.fm_options = struct();
    inputs.fm_options.time_dependent_scaling = true;
    inputs.fm_options.time_dependent_cover = false;
    inputs.fm_options.time_dependent_erosion = false;
    inputs.fm_options.use_full_intervals = true;

    inputs.time_dependent_scaling = true;
    inputs.time_dependent_cover = false;
    inputs.time_dependent_erosion = false;

end


function data_out = prune_unusable_nuclide_channels(data_in, context_label)

    if nargin < 2 || isempty(context_label)
        context_label = 'data';
    end

    data_out = data_in;
    n_disabled = [0 0 0];

    if iscell(data_out)
        for ii = 1:numel(data_out)
            [data_out{ii}, disabled] = prune_one_sample_nuclides(data_out{ii});
            n_disabled = n_disabled + disabled;
        end
    else
        for ii = 1:numel(data_out)
            [data_out(ii), disabled] = prune_one_sample_nuclides(data_out(ii));
            n_disabled = n_disabled + disabled;
        end
    end

    if any(n_disabled > 0)
        fprintf(['Figure 04 data check (%s): disabled unusable active nuclide ', ...
            'flags [10Be=%d, 14C=%d, 26Al=%d] because required forward-model ', ...
            'fields were absent.\n'], context_label, n_disabled(1), n_disabled(2), n_disabled(3));
    end

end

function [s, disabled] = prune_one_sample_nuclides(s)

    disabled = [0 0 0];

    specs = { ...
        struct('flag', 'nuclide10', 'N', 'N10', 'dN', 'dN10', 'sf', 'sf10', 'cp', 'cp10'), ...
        struct('flag', 'nuclide14', 'N', 'N14', 'dN', 'dN14', 'sf', 'sf14', 'cp', 'cp14'), ...
        struct('flag', 'nuclide26', 'N', 'N26', 'dN', 'dN26', 'sf', 'sf26', 'cp', 'cp26')};

    for jj = 1:numel(specs)
        sp = specs{jj};
        is_active = isfield(s, sp.flag) && s.(sp.flag) == 1;
        if ~is_active
            continue
        end

        has_forward_fields = isfield(s, sp.sf) && isfield(s, sp.cp);
        has_measurement_fields = isfield(s, sp.N) && isfield(s, sp.dN);

        if ~has_forward_fields || ~has_measurement_fields
            s.(sp.flag) = 0;
            disabled(jj) = 1;
        end
    end

end

function data_out = activate_one_surface_sample_all_nuclides(data_in)

    data_out = data_in;

    if numel(data_out) ~= 1
        error('activate_one_surface_sample_all_nuclides expects exactly one raw sample.');
    end

    data_out.nuclide10 = 1;
    data_out.nuclide14 = 1;
    data_out.nuclide26 = 1;

    if field_missing_or_invalid(data_out, 'N10');  data_out.N10 = 1;  end
    if field_missing_or_invalid(data_out, 'dN10'); data_out.dN10 = 1; end
    if field_missing_or_invalid(data_out, 'N14');  data_out.N14 = 1;  end
    if field_missing_or_invalid(data_out, 'dN14'); data_out.dN14 = 1; end
    if field_missing_or_invalid(data_out, 'N26');  data_out.N26 = 1;  end
    if field_missing_or_invalid(data_out, 'dN26'); data_out.dN26 = 1; end

end

function surface_panel = build_surface_panel_data(core_data_synthetic, truth_out, ...
    mc_out, selection)


    surface_panel = struct();
    surface_panel.available = false;
    surface_panel.message = '';
    surface_panel.entries = struct('nuclide', {}, 'label', {}, 'sample_index', {}, ...
        'depth_cm', {}, 'obs', {}, 'sig', {}, 'accepted_ratio', {}, ...
        'truth_ratio', {}, 'best_ratio', {});

    accepted_idx = selection.accepted_indices;
    if isempty(accepted_idx)
        accepted_idx = selection.best_idx;
    end

    specs = { ...
        struct('nuclide', 10, 'label', '^{10}Be', ...
            'pred_field', 'predN_10', 'N_field', 'N10', 'dN_field', 'dN10', ...
            'flag_field', 'nuclide10'), ...
        struct('nuclide', 14, 'label', '^{14}C', ...
            'pred_field', 'predN_14', 'N_field', 'N14', 'dN_field', 'dN14', ...
            'flag_field', 'nuclide14'), ...
        struct('nuclide', 26, 'label', '^{26}Al', ...
            'pred_field', 'predN_26', 'N_field', 'N26', 'dN_field', 'dN26', ...
            'flag_field', 'nuclide26')};

    n_samples = numel(core_data_synthetic);

    for jj = 1:numel(specs)

        sp = specs{jj};

        if ~isfield(mc_out, sp.pred_field) || isempty(mc_out.(sp.pred_field)) || ...
                ~isfield(truth_out, sp.pred_field) || isempty(truth_out.(sp.pred_field))
            continue
        end

        pred = mc_out.(sp.pred_field);
        truth_pred = truth_out.(sp.pred_field);

        valid = false(1, n_samples);
        depth_cm = NaN(1, n_samples);

        for ii = 1:n_samples

            s = core_data_synthetic{ii};
            depth_cm(ii) = raw_sample_depth_cm(s, ii);

            has_measurement = isfield(s, sp.flag_field) && s.(sp.flag_field) == 1 && ...
                isfield(s, sp.N_field) && isfield(s, sp.dN_field) && ...
                ~isempty(s.(sp.N_field)) && ~isempty(s.(sp.dN_field)) && ...
                isfinite(s.(sp.N_field)) && s.(sp.N_field) > 0 && ...
                isfinite(s.(sp.dN_field)) && s.(sp.dN_field) > 0;

            has_prediction = size(pred, 2) >= ii && ...
                any(isfinite(pred(:, ii))) && ...
                size(truth_pred, 2) >= ii && isfinite(truth_pred(1, ii));

            valid(ii) = has_measurement && has_prediction && isfinite(depth_cm(ii));

        end

        if ~any(valid)
            continue
        end

        valid_idx = find(valid);
        [~, k] = min(depth_cm(valid_idx));
        sample_idx = valid_idx(k);
        s = core_data_synthetic{sample_idx};

        rows = accepted_idx(:);
        rows = rows(rows >= 1 & rows <= size(pred, 1));
        accepted_ratio = pred(rows, sample_idx) ./ s.(sp.N_field);
        accepted_ratio = accepted_ratio(isfinite(accepted_ratio));

        best_ratio = NaN;
        if selection.best_idx >= 1 && selection.best_idx <= size(pred, 1)
            best_ratio = pred(selection.best_idx, sample_idx) ./ s.(sp.N_field);
        end

        e = struct();
        e.nuclide = sp.nuclide;
        e.label = sp.label;
        e.sample_index = sample_idx;
        e.depth_cm = depth_cm(sample_idx);
        e.obs = s.(sp.N_field);
        e.sig = s.(sp.dN_field);
        e.accepted_ratio = accepted_ratio(:)';
        e.truth_ratio = truth_pred(1, sample_idx) ./ s.(sp.N_field);
        e.best_ratio = best_ratio;

        surface_panel.entries(end+1) = e;

    end

    surface_panel.available = ~isempty(surface_panel.entries);

end

function z = raw_sample_depth_cm(sample, fallback_idx)

    z = NaN;

    if isfield(sample, 'top_z_cm') && isfield(sample, 'bottom_z_cm')
        z = mean([sample.top_z_cm(:); sample.bottom_z_cm(:)], 'omitnan');
    elseif isfield(sample, 'top_z') && isfield(sample, 'bottom_z')
        z = mean([sample.top_z(:); sample.bottom_z(:)], 'omitnan');
    elseif isfield(sample, 'depth_cm')
        z = sample.depth_cm;
    elseif isfield(sample, 'depth')
        z = sample.depth;
    end

    if ~isfinite(z)
        z = fallback_idx;
    end

end


function tf = field_missing_or_invalid(s, field_name)

    tf = true;

    if ~isfield(s, field_name)
        return
    end

    value = s.(field_name);
    if isempty(value)
        return
    end

    if isnumeric(value) || islogical(value)
        tf = ~all(isfinite(value(:)));
    else
        tf = false;
    end

end


function inputs = build_periods_inputs_from_scenario(mc_inputs, mc_out, idx, ...
    rock_density, expo_mids_ka, mids_type)

    inputs = base_periods_inputs(rock_density, expo_mids_ka, mids_type);

    inputs.rand_start_t = mc_out.start_time_ka(idx);
    inputs.rand_expo_duration = mc_out.expo_duration_ka(idx);
    inputs.rand_subaerial_ero = mc_inputs.rand_subaerial_ero(idx);
    inputs.rand_subglacial_ero = mc_inputs.rand_subglacial_ero(idx);
    inputs.initial_inventory_mode = 'zero';

end


function data_out = apply_synthetic_measurements(data_in, truth_out, synthetic_options)

    data_out = data_in;

    pred10 = get_prediction_row(truth_out, 'predN_10', numel(data_out));
    pred14 = get_prediction_row(truth_out, 'predN_14', numel(data_out));
    pred26 = get_prediction_row(truth_out, 'predN_26', numel(data_out));

    for ii = 1:numel(data_out)

        if is_active_sample_nuclide(data_out{ii}, 10) && isfinite(pred10(ii))
            data_out{ii}.N10 = pred10(ii);
            data_out{ii}.dN10 = max(abs(pred10(ii)) .* synthetic_options.rel_sigma_10, ...
                synthetic_options.min_sigma_10);
        end

        if is_active_sample_nuclide(data_out{ii}, 14) && isfinite(pred14(ii))
            data_out{ii}.N14 = pred14(ii);
            data_out{ii}.dN14 = max(abs(pred14(ii)) .* synthetic_options.rel_sigma_14, ...
                synthetic_options.min_sigma_14);
        end

        if is_active_sample_nuclide(data_out{ii}, 26) && isfinite(pred26(ii))
            data_out{ii}.N26 = pred26(ii);
            data_out{ii}.dN26 = max(abs(pred26(ii)) .* synthetic_options.rel_sigma_26, ...
                synthetic_options.min_sigma_26);
        end

    end

end

function tf = is_active_sample_nuclide(sample, nuclide)

    switch nuclide
        case 10
            flag = 'nuclide10'; sf = 'sf10'; cp = 'cp10';
        case 14
            flag = 'nuclide14'; sf = 'sf14'; cp = 'cp14';
        case 26
            flag = 'nuclide26'; sf = 'sf26'; cp = 'cp26';
        otherwise
            error('Unsupported nuclide.');
    end

    tf = isfield(sample, flag) && sample.(flag) == 1 && ...
        isfield(sample, sf) && isfield(sample, cp);

end


function pred = get_prediction_row(model_out, field_name, n)

    pred = NaN(1, n);
    if isfield(model_out, field_name) && ~isempty(model_out.(field_name))
        raw = model_out.(field_name);
        pred(1:min(n, size(raw, 2))) = raw(1, 1:min(n, size(raw, 2)));
    end

end

function selection = select_mc_scenarios(mc_out, n_iterations)

    if isfield(mc_out, 'accepted_all') && any(mc_out.accepted_all)
        accepted = logical(mc_out.accepted_all(:))';
        description = sprintf('%d scenarios passed accepted_all reduced-chi-square screening.', nnz(accepted));
    elseif isfield(mc_out, 'accepted_1014') && any(mc_out.accepted_1014)
        accepted = logical(mc_out.accepted_1014(:))';
        description = sprintf('%d scenarios passed accepted_1014 screening; using 10Be+14C screen.', nnz(accepted));
    else
        metric = get_fit_metric(mc_out, n_iterations);
        [~, order] = sort(metric);
        n_keep = min([max(15, ceil(0.08 .* n_iterations)), n_iterations]);
        accepted = false(1, n_iterations);
        accepted(order(1:n_keep)) = true;
        description = sprintf(['No formal accepted_all scenarios found in this MC run; ', ...
            'using the best %d scenarios by rchi2_all for layout/compatibility display.'], n_keep);
    end

    metric = get_fit_metric(mc_out, n_iterations);
    [~, best_idx] = min(metric);

    if isempty(best_idx) || ~isfinite(metric(best_idx))
        best_idx = 1;
    end

    selection.accepted = accepted;
    selection.accepted_indices = find(accepted);
    selection.n_accepted = nnz(accepted);
    selection.best_idx = best_idx;
    selection.fit_metric = metric;
    selection.description = description;

end

function metric = get_fit_metric(mc_out, n_iterations)

    candidates = {'rchi2_all', 'rchi2_1014', 'rchi2_1026', ...
        'rChi2_1014', 'rChi2_1026', 'misfit_1014', 'misfit_1026'};

    metric = Inf(1, n_iterations);

    for ii = 1:numel(candidates)
        f = candidates{ii};
        if isfield(mc_out, f) && ~isempty(mc_out.(f))
            raw = mc_out.(f);
            raw = raw(:)';
            raw(~isfinite(raw)) = Inf;
            metric(1:min(n_iterations, numel(raw))) = raw(1:min(n_iterations, numel(raw)));
            return
        end
    end

end

function history = build_periods_history(start_time_ka, expo_mids_ka, period_duration_ka, ...
    mids_type, model_interval)

    exposed = var_periods_logical(start_time_ka, expo_mids_ka, ...
        period_duration_ka, mids_type, [], [], model_interval);

    history = struct();
    history.raw = exposed;
    history.start_time_ka = start_time_ka;
    history.period_duration_ka = period_duration_ka;
    history.expo_mids_ka = expo_mids_ka;
    history.mids_type = mids_type;
    history.time_exposed_ka = exposed.time_exposed ./ 1000;
    history.time_buried_ka = exposed.time_buried ./ 1000;

end

function [zmin, zmax] = get_core_depth_limits(data)

    z = [];

    for ii = 1:numel(data)
        if isfield(data{ii}, 'top_z_cm')
            z(end+1) = data{ii}.top_z_cm;
        end
        if isfield(data{ii}, 'bottom_z_cm')
            z(end+1) = data{ii}.bottom_z_cm;
        end
    end

    z = z(isfinite(z));

    if isempty(z)
        zmin = 0;
        zmax = 100;
    else
        zmin = max(0, min(z));
        zmax = max(z);
    end

end

function fig = plot_figure04(figure_data, run_options)

    if nargin < 2 || isempty(run_options)
        run_options = struct();
    end
    if ~isfield(run_options, 'max_profile_lines') || isempty(run_options.max_profile_lines)
        run_options.max_profile_lines = 80;
    end
    if ~isfield(run_options, 'max_history_lines') || isempty(run_options.max_history_lines)
        run_options.max_history_lines = 70;
    end

    col = figure_colours();

    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 30 17.5]);

    tl = tiledlayout(fig, 2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

    axA = nexttile(tl, 1, [1 4]);
    plot_history_panel(axA, figure_data, run_options.max_history_lines, col);

    axB = nexttile(tl, 5);
    plot_parameter_recovery_panel(axB, figure_data, col);

    axC = nexttile(tl, 6, [1 2]);
    axD = nexttile(tl, 8);
    axE = nexttile(tl, 9);
    axF = nexttile(tl, 10);

    plot_surface_sample_panel(axC, figure_data, col);
    plot_depth_profile_panel(axD, figure_data, 10, run_options.max_profile_lines, col, true, 'D');
    plot_depth_profile_panel(axE, figure_data, 14, run_options.max_profile_lines, col, false, 'E');
    plot_depth_profile_panel(axF, figure_data, 26, run_options.max_profile_lines, col, false, 'F');

end

function plot_history_panel(ax, figure_data, max_history_lines, col)

    axes(ax);
    cla(ax); hold(ax, 'on');

    truth = figure_data.truth;
    bf = figure_data.MC_results.bestfits_core;
    selected = figure_data.MC_selection.accepted_indices;
    model_interval = figure_data.model_interval;

    max_time = max([truth.start_time_ka, max_safe(bf.start_time_ka)]);
    max_time = ceil(max_time ./ 10) .* 10;

    plot_idx = selected;
    if numel(plot_idx) > max_history_lines
        keep = unique(round(linspace(1, numel(plot_idx), max_history_lines)));
        plot_idx = plot_idx(keep);
    end
    if isempty(plot_idx)
        plot_idx = figure_data.MC_selection.best_idx;
    end

    yvals = linspace(0.22, 0.86, numel(plot_idx));

    for jj = 1:numel(plot_idx)
        ii = plot_idx(jj);
        hist_i = build_periods_history(bf.start_time_ka(ii), truth.expo_mids_ka, ...
            bf.expo_duration_ka(ii), truth.mids_type, model_interval);
        plot_history_segments(ax, hist_i.raw, yvals(jj), 0.9, col.accepted_exposed, col.accepted_buried);
    end

    ytruth = 0.08;
    plot_history_segments(ax, figure_data.truth_history.raw, ytruth, 4.0, col.truth_exposed, col.truth_burial);

    for ii = 1:numel(truth.expo_mids_ka)
        plot(ax, [truth.expo_mids_ka(ii) truth.expo_mids_ka(ii)], [0.12 1.02], ':', ...
            'Color', [0.35 0.35 0.35], 'LineWidth', 0.7);
    end

    h_truth_exp = plot(ax, NaN, NaN, '-', 'Color', col.truth_exposed, 'LineWidth', 3.0);
    h_truth_bur = plot(ax, NaN, NaN, '-', 'Color', col.truth_burial, 'LineWidth', 3.0);
    h_mc_exp = plot(ax, NaN, NaN, '-', 'Color', col.accepted_exposed, 'LineWidth', 1.2);
    h_mc_bur = plot(ax, NaN, NaN, '-', 'Color', col.accepted_buried, 'LineWidth', 1.2);

    set(ax, 'XLim', [0 max_time], 'YLim', [0 1.08], ...
        'YTick', [], 'Box', 'on', 'Layer', 'top', 'FontSize', 8);
    grid(ax, 'on'); ax.GridAlpha = 0.15;
    xlabel(ax, 'Time (ka)');
    ylabel(ax, 'Accepted MC histories');

    legend(ax, [h_truth_exp h_truth_bur h_mc_exp h_mc_bur], ...
        {'Truth exposed', 'Truth buried', 'Accepted exposed', 'Accepted buried'}, ...
        'Location', 'northeast', 'Box', 'off', 'FontSize', 7, 'NumColumns', 2);

end

function plot_history_segments(ax, exposed_or_not, y, line_width, exposed_colour, buried_colour)

    t0 = exposed_or_not.reduced_time(:)' ./ 1000;
    dt = exposed_or_not.reduced_interval_time(:)' ./ 1000;
    is_exposed = logical(exposed_or_not.reduced_logical(:)');

    for ii = 1:numel(dt)

        if dt(ii) <= 0 || ~isfinite(t0(ii)) || ~isfinite(dt(ii))
            continue
        end

        t_old = t0(ii);
        t_young = max(0, t_old - dt(ii));

        if is_exposed(ii)
            this_col = exposed_colour;
        else
            this_col = buried_colour;
        end

        plot(ax, [t_young t_old], [y y], '-', ...
            'Color', this_col, 'LineWidth', line_width);

    end

end

function plot_parameter_recovery_panel(ax, figure_data, col)

    axes(ax);
    cla(ax); hold(ax, 'on');

    selected = figure_data.MC_selection.accepted;
    params = figure_data.mc_params;
    truth = figure_data.truth;

    values = cell(1, 4);
    values{1} = params.start_time_ka(:)' ./ truth.start_time_ka;
    values{2} = params.period_duration_ka(:)' ./ truth.period_duration_ka;
    values{3} = params.total_exposure_ka(:)' ./ truth.total_exposure_ka;
    values{4} = params.subaerial_erosion_mmka(:)' ./ truth.subaerial_erosion_mmka;

    labels = { ...
        sprintf('Start time (%.0f ka)', truth.start_time_ka), ...
        sprintf('Window duration (%.0f ka)', truth.period_duration_ka), ...
        sprintf('Total exposure (%.0f ka)', truth.total_exposure_ka), ...
        sprintf('Erosion (%.0f mm ka^{-1})', truth.subaerial_erosion_mmka)};

    n = numel(values);
    y = n:-1:1;

    for ii = 1:n
        vals = values{ii};
        vals = vals(selected & isfinite(vals));
        if isempty(vals)
            vals = values{ii};
            vals = vals(isfinite(vals));
        end

        pct = local_percentiles(vals, [2.5 16 50 84 97.5]);

        plot(ax, [pct(1) pct(5)], [y(ii) y(ii)], '-', ...
            'Color', [0.72 0.72 0.72], 'LineWidth', 5);
        plot(ax, [pct(2) pct(4)], [y(ii) y(ii)], '-', ...
            'Color', [0.38 0.38 0.38], 'LineWidth', 5);
        plot(ax, pct(3), y(ii), 'o', 'MarkerFaceColor', col.accepted_marker, ...
            'MarkerEdgeColor', 'k', 'MarkerSize', 5);
    end

    plot(ax, [1 1], [0.45 n+0.55], '--', 'Color', col.truth_line, 'LineWidth', 1.2);

    set(ax, 'YLim', [0.45 n+0.55]);
    set(ax, 'YTick', 1:n);
    set(ax, 'YTickLabel', labels(n:-1:1));
    set(ax, 'XLim', [0 2.05], 'Box', 'on', 'Layer', 'top', 'FontSize', 8);
    grid(ax, 'on'); ax.GridAlpha = 0.15;
    xlabel(ax, 'Accepted / imposed value');

    text(ax, 1.1, n+0.42, 'Truth', 'FontSize', 7, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');

end


function plot_surface_sample_panel(ax, figure_data, col)

    axes(ax);
    cla(ax); hold(ax, 'on');

    if ~isfield(figure_data, 'surface_panel') || ...
            ~isfield(figure_data.surface_panel, 'available') || ...
            ~figure_data.surface_panel.available || ...
            ~isfield(figure_data.surface_panel, 'entries') || ...
            isempty(figure_data.surface_panel.entries)

        set(ax, 'Box', 'on', 'Layer', 'top', 'FontSize', 8);
        text(ax, 0.5, 0.5, 'No valid shallow core-sample nuclides', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center', ...
            'FontSize', 8);
    end

    entries = figure_data.surface_panel.entries;
    n = numel(entries);
    x = 1:n;

    y_all = [];

    for jj = 1:n

        e = entries(jj);

        switch e.nuclide
            case 10
                nuc_colour = col.be10;
            case 14
                nuc_colour = col.c14;
            case 26
                nuc_colour = col.al26;
            otherwise
                nuc_colour = [0.3 0.3 0.3];
        end

        vals = e.accepted_ratio;
        vals = vals(isfinite(vals));
        if ~isempty(vals)
            jitter = 0.12 .* (rand(size(vals)) - 0.5);
            plot(ax, x(jj) + jitter, vals, '.', ...
                'Color', [0.72 0.72 0.72], 'MarkerSize', 5);
            y_all = [y_all; vals(:)];
        end

        err = e.sig ./ e.obs;
        plot(ax, [x(jj) x(jj)], [1-err 1+err], '-', ...
            'Color', nuc_colour, 'LineWidth', 4);

        plot(ax, x(jj)-0.10, e.truth_ratio, 's', ...
            'MarkerFaceColor', 'w', 'MarkerEdgeColor', col.truth_line, ...
            'MarkerSize', 5, 'LineWidth', 1.1);

        plot(ax, x(jj)+0.10, e.best_ratio, 'o', ...
            'MarkerFaceColor', col.accepted_marker, 'MarkerEdgeColor', 'k', ...
            'MarkerSize', 5);

        y_all = [y_all; 1-err; 1+err; e.truth_ratio; e.best_ratio];

    end

    yline(ax, 1, '--', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.0);

    xlabels = cell(1, n);
    for jj = 1:n
        xlabels{jj} = entries(jj).label;
    end

    y_all = y_all(isfinite(y_all));
    if isempty(y_all)
        ylim(ax, [0.5 1.5]);
    else
        ymin = min(y_all);
        ymax = max(y_all);
        pad = max(0.10, 0.12 .* (ymax - ymin));
        ylim(ax, [max(0, ymin - pad), ymax + pad]);
    end

    set(ax, 'XLim', [0.5 n+0.5], ...
        'XTick', x, 'XTickLabel', xlabels, ...
        'Box', 'on', 'Layer', 'top', 'FontSize', 8);
    grid(ax, 'on'); ax.GridAlpha = 0.15;
    ylabel(ax, 'Prediction / synthetic measurement');
    xlabel(ax, 'Surface sample for each nuclide');

    h1 = plot(ax, NaN, NaN, '.', 'Color', [0.72 0.72 0.72], 'MarkerSize', 10);
    h2 = plot(ax, NaN, NaN, 's', 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', col.truth_line, 'LineWidth', 1.1);
    h3 = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', col.accepted_marker, ...
        'MarkerEdgeColor', 'k');
    h4 = plot(ax, NaN, NaN, '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 4);

    legend(ax, [h1 h2 h3 h4], ...
        {'Accepted MC', 'Truth', 'Best MC', '\pm1\sigma'}, ...
        'Location', 'southoutside', 'Box', 'off', 'FontSize', 7, ...
        'NumColumns', 4);

end


function plot_depth_profile_panel(ax, figure_data, nuclide, max_profile_lines, col, show_ylabel, panel_label)

    axes(ax);
    cla(ax); hold(ax, 'on');

    bf = figure_data.MC_results.bestfits_core;
    data = figure_data.core_data_synthetic;
    selected = figure_data.MC_selection.accepted_indices;
    best_idx = figure_data.MC_selection.best_idx;

    switch nuclide
        case 10
            pred_field = 'predN_10';
            truth_vals = get_profile_values(figure_data.truth_profile, 'N10');
            best_vals = get_profile_values(figure_data.best_profile, 'N10');
            nuclide_title = '^{10}Be';
            nuclide_colour = col.be10;
        case 14
            pred_field = 'predN_14';
            truth_vals = get_profile_values(figure_data.truth_profile, 'N14');
            best_vals = get_profile_values(figure_data.best_profile, 'N14');
            nuclide_title = '^{14}C';
            nuclide_colour = col.c14;
        case 26
            pred_field = 'predN_26';
            truth_vals = get_profile_values(figure_data.truth_profile, 'N26');
            best_vals = get_profile_values(figure_data.best_profile, 'N26');
            nuclide_title = '^{26}Al';
            nuclide_colour = col.al26;
        otherwise
            error('Unsupported nuclide.');
    end

    depth_mid = get_profile_values(figure_data.truth_profile, 'depth_mid_cm');

    [N_meas, dN_meas, valid_cols, ~, depth_top, depth_bottom] = ...
        get_measured_for_nuclide(data, nuclide);

    if isfield(bf, pred_field)
        pred = bf.(pred_field);
    else
        pred = NaN(0, numel(data));
    end

    plot_idx = selected;
    if numel(plot_idx) > max_profile_lines
        keep = unique(round(linspace(1, numel(plot_idx), max_profile_lines)));
        plot_idx = plot_idx(keep);
    end

    if isempty(plot_idx)
        plot_idx = best_idx;
    end

    h_mc = [];
    if ~isempty(pred)
        for jj = 1:numel(plot_idx)
            h_this = plot_prediction_segments(ax, pred, plot_idx(jj), valid_cols, ...
                depth_top, depth_bottom, [0.76 0.76 0.76], 0.55);
            if isempty(h_mc) && isgraphics(h_this)
                h_mc = h_this;
            end
        end
    end

    h_truth = plot_profile_curve(ax, truth_vals, depth_mid, ...
        col.truth_line, 1.8, '-');

    h_best = plot_profile_curve(ax, best_vals, depth_mid, ...
        col.accepted_marker, 2.1, '--');

    h_meas = plot_measured_boxes(ax, N_meas, dN_meas, valid_cols, ...
        depth_top, depth_bottom, nuclide_colour);

    set(ax, 'YDir', 'reverse', 'Box', 'on', 'Layer', 'top', 'FontSize', 8);
    grid(ax, 'on'); ax.GridAlpha = 0.15;

    all_bottoms = [depth_bottom{valid_cols}];
    if isempty(all_bottoms)
        ylim(ax, [0 120]);
    else
        ylim(ax, [-0.1 max(all_bottoms) .* 1.10]);
    end

    xlabel(ax, sprintf('%s (k atoms g^{-1})', nuclide_title));
    if show_ylabel
        ylabel(ax, 'Depth below surface (cm)');
    else
        ylabel(ax, '');
    end

    x_vals = collect_profile_x_values(pred, plot_idx, best_idx, valid_cols, ...
        N_meas, dN_meas, truth_vals, best_vals);
    x_vals = x_vals(isfinite(x_vals));
    if ~isempty(x_vals)
        x_min = min([0, min(x_vals)]);
        x_max = max(x_vals);
        if x_max > x_min
            xlim(ax, [x_min, x_max .* 1.08]);
        end
    end

    if ~any(valid_cols)
        text(ax, 0.5, 0.5, sprintf('No active %s depth-profile samples', nuclide_title), ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    if show_ylabel
        if isempty(h_mc) || ~isgraphics(h_mc)
            h_mc = plot(ax, NaN, NaN, '-', 'Color', [0.76 0.76 0.76], 'LineWidth', 0.55);
        end
        legend(ax, [h_meas h_mc h_best h_truth], ...
            {'Synthetic \pm1\sigma', 'Accepted MC', 'Best MC', 'Synthetic truth'}, ...
            'Location', 'southoutside', 'Box', 'off', 'FontSize', 7, ...
            'NumColumns', 2);
    end

end

function vals = get_profile_values(profile, field_name)

    if isfield(profile, field_name)
        vals = profile.(field_name);
    else
        vals = NaN(size(profile.depth_mid_cm));
    end

end


function h = plot_profile_curve(ax, N, depth_cm, plot_colour, line_width, line_style)

    valid = isfinite(N) & isfinite(depth_cm);
    h = plot(ax, N(valid) ./ 1000, depth_cm(valid), line_style, ...
        'Color', plot_colour, 'LineWidth', line_width);

end

function h = plot_prediction_segments(ax, pred, scen_idx, valid_cols, ...
    depth_top, depth_bottom, plot_colour, line_width)

    h = gobjects(1);

    if isempty(pred) || scen_idx < 1 || scen_idx > size(pred, 1)
        return
    end

    this_pred = pred(scen_idx, :);

    for ii = 1:numel(valid_cols)
        if ~valid_cols(ii) || ii > numel(this_pred) || ~isfinite(this_pred(ii))
            continue
        end

        top = depth_top{ii};
        bottom = depth_bottom{ii};
        if isempty(top) || isempty(bottom)
            continue
        end

        x = this_pred(ii) ./ 1000;
        for jj = 1:numel(top)
            if ~isfinite(top(jj)) || ~isfinite(bottom(jj))
                continue
            end
            h_this = plot(ax, [x x], [top(jj) bottom(jj)], '-', ...
                'Color', plot_colour, 'LineWidth', line_width);
            if isempty(h) || ~isgraphics(h)
                h = h_this;
            end
        end
    end

end

function h_meas = plot_measured_boxes(ax, N_meas, dN_meas, valid_cols, ...
    depth_top, depth_bottom, plot_colour)

    h_meas = gobjects(1);

    for ii = 1:numel(N_meas)

        if ~valid_cols(ii) || ~isfinite(N_meas(ii)) || ~isfinite(dN_meas(ii))
            continue
        end

        N_low = N_meas(ii) - dN_meas(ii);
        N_upp = N_meas(ii) + dN_meas(ii);
        xx_box = [N_low N_low N_upp N_upp N_low] ./ 1000;

        top = depth_top{ii};
        bottom = depth_bottom{ii};

        for jj = 1:numel(top)
            yy_box = [top(jj) bottom(jj) bottom(jj) top(jj) top(jj)];
            h = plot(ax, xx_box, yy_box, '-', 'Color', plot_colour, 'LineWidth', 1.1);
            if isempty(h_meas) || ~isgraphics(h_meas)
                h_meas = h;
            end
        end

        xx_mean = [N_meas(ii) N_meas(ii)] ./ 1000;
        yy_mean = [min(top) max(bottom)];
        plot(ax, xx_mean, yy_mean, '-', 'Color', lighten_colour(plot_colour, 0.55), ...
            'LineWidth', 0.9);

    end

    if isempty(h_meas) || ~isgraphics(h_meas)
        h_meas = plot(ax, NaN, NaN, '-', 'Color', plot_colour, 'LineWidth', 1.1);
    end

end

function x_vals = collect_profile_x_values(pred, plot_idx, best_idx, valid_cols, ...
    N_meas, dN_meas, truth_vals, best_vals)

    x_vals = [];

    idx = unique([plot_idx(:); best_idx(:)]);
    if ~isempty(pred)
        idx = idx(idx >= 1 & idx <= size(pred, 1));
    else
        idx = [];
    end

    if ~isempty(idx)
        pred_vals = pred(idx, valid_cols) ./ 1000;
        x_vals = [x_vals; pred_vals(:)];
    end

    x_vals = [x_vals; ...
        (N_meas(:) - dN_meas(:)) ./ 1000; ...
        (N_meas(:) + dN_meas(:)) ./ 1000; ...
        truth_vals(:) ./ 1000; ...
        best_vals(:) ./ 1000];

end

function [N_meas, dN_meas, valid_cols, profile_depth, depth_top, depth_bottom] = ...
    get_measured_for_nuclide(data, nuclide)

    n = numel(data);

    N_meas = NaN(1, n);
    dN_meas = NaN(1, n);
    valid_cols = false(1, n);
    profile_depth = NaN(1, n);
    depth_top = cell(1, n);
    depth_bottom = cell(1, n);

    for ii = 1:n

        sample = data{ii};

        switch nuclide
            case 10
                N_field = 'N10';
                dN_field = 'dN10';
                flag_field = 'nuclide10';
                weight_field = 'weight10';
            case 14
                N_field = 'N14';
                dN_field = 'dN14';
                flag_field = 'nuclide14';
                weight_field = 'weight14';
            case 26
                N_field = 'N26';
                dN_field = 'dN26';
                flag_field = 'nuclide26';
                weight_field = 'weight26';
            otherwise
                error('Unsupported nuclide.');
        end

        depth_top{ii} = NaN;
        depth_bottom{ii} = NaN;

        has_nuclide = isfield(sample, flag_field) && sample.(flag_field) == 1 && ...
            isfield(sample, N_field) && isfield(sample, dN_field) && ...
            ~isempty(sample.(N_field)) && isfinite(sample.(N_field));

        if has_nuclide

            N_meas(ii) = sample.(N_field);
            dN_meas(ii) = sample.(dN_field);

            [top_z, bottom_z, weights] = get_nuclide_depths_cm(sample, nuclide, weight_field);

            depth_top{ii} = top_z;
            depth_bottom{ii} = bottom_z;

            mid_z = (top_z + bottom_z) ./ 2;
            good = isfinite(mid_z) & isfinite(weights) & weights > 0;

            if any(good)
                profile_depth(ii) = sum(mid_z(good) .* weights(good)) ./ sum(weights(good));
            else
                profile_depth(ii) = mean(mid_z, 'omitnan');
            end

            valid_cols(ii) = true;

        end
    end

end

function [top_z, bottom_z, weights] = get_nuclide_depths_cm(sample, nuclide, weight_field)

    switch nuclide
        case 10
            top_fields = {'top_z_10', 'top_z_cm', 'top_z'};
            bottom_fields = {'bottom_z_10', 'bottom_z_cm', 'bottom_z'};
        case 14
            top_fields = {'top_z_14', 'top_z_cm', 'top_z'};
            bottom_fields = {'bottom_z_14', 'bottom_z_cm', 'bottom_z'};
        case 26
            top_fields = {'top_z_26', 'top_z_cm', 'top_z'};
            bottom_fields = {'bottom_z_26', 'bottom_z_cm', 'bottom_z'};
    end

    top_z = [];
    bottom_z = [];

    for ii = 1:numel(top_fields)
        if isfield(sample, top_fields{ii}) && isfield(sample, bottom_fields{ii})
            top_z = sample.(top_fields{ii});
            bottom_z = sample.(bottom_fields{ii});
            break
        end
    end

    if isempty(top_z)
        top_z = NaN;
        bottom_z = NaN;
    end

    top_z = top_z(:)';
    bottom_z = bottom_z(:)';

    if isfield(sample, weight_field) && ~isempty(sample.(weight_field))
        weights = sample.(weight_field);
        weights = weights(:)';
    else
        weights = ones(size(top_z));
    end

    if numel(weights) ~= numel(top_z)
        weights = ones(size(top_z));
    end

end

function vals = local_percentiles(x, pct)

    x = x(:);
    x = x(isfinite(x));
    pct = pct(:)';

    if isempty(x)
        vals = NaN(size(pct));
        return
    end

    x = sort(x);
    n = numel(x);

    if n == 1
        vals = repmat(x, size(pct));
        return
    end

    p = 1 + (pct ./ 100) .* (n - 1);
    lo = floor(p);
    hi = ceil(p);
    frac = p - lo;

    vals = x(lo)' .* (1 - frac) + x(hi)' .* frac;

end

function m = max_safe(x)

    x = x(isfinite(x));
    if isempty(x)
        m = NaN;
    else
        m = max(x);
    end

end

function c = lighten_colour(c0, amount)

    c = c0 + (1 - c0) .* amount;
    c = min(max(c, 0), 1);

end

function col = figure_colours()

    col = struct();
    col.truth_line = [0.05 0.05 0.05];
    col.truth_exposed = [0.847, 0.371, 0.0078];
    col.truth_burial = [0.40, 0.66, 0.81];
    col.accepted_marker = [0.291 0.660 0.279];

    col.accepted_exposed = lighten_colour(col.truth_exposed, 0.35);
    col.accepted_buried = lighten_colour(col.truth_burial, 0.25);

    col.be10 = [0.208 0.475 0.694];
    col.c14  = [0.860 0.098 0.106];
    col.al26 = [0.962 0.479 0.000];

end
