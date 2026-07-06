%% Function to set up and run model for Figure 06
% Demonstration of the iceHIST model suite.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu

function varargout = paperfig_fig06_helper(action, varargin)

switch lower(char(action))
    case 'required_functions'
        varargout{1} = { 'get_data_101426', 'get_pars', 'prepare_model_data_for_forward', 'icesurface_core', 'make_ice_surface_history', 'param_rand_gen' };
    case 'build'
        [varargout{1:nargout}] = build_figure06_core_lowstand_data(varargin{:});
    case 'plot'
        varargout{1} = plot_figure06(varargin{:});
    otherwise
        error('Unknown helper action: %s', action);
end

end


function figure_data = build_figure06_core_lowstand_data(data_file, run_options)

    fprintf('Building Figure 06 data with core-only IceSurface Monte Carlo engines...\n');

    scaling_model = 'LSDn';
    rock_density = 2.70;             % g cm^-3
    prod_max_depth_m = 1000;         % m
    production_rates = [];           % use model defaults
    prod_max_depth_gcm2 = prod_max_depth_m .* 100 .* rock_density;
    model_interval = 1000;           % yr

    core_input_name = fullfile('Measured_datasets', 'exampleCoreData_101426');
    nuclides_to_model = ["10Be", "14C", "26Al"];

    core_sample_data = get_data_101426(core_input_name);
    core_sample_data = get_pars(core_sample_data, scaling_model, ...
        prod_max_depth_gcm2, production_rates);
    core_data_original = prepare_model_data_for_forward(core_sample_data, nuclides_to_model);

    base_inputs = struct();
    base_inputs.nuclides = {'10Be', '14C', '26Al'};

    base_inputs.acceptance_mode = 'reduced_chi2';
    base_inputs.reduced_chi2_threshold = 5.0;
    base_inputs.combine_mode = 'all';
    base_inputs.consistency_rule = 'all';

    base_inputs.initial_inventory_mode = 'zero';
    base_inputs.inheritance10_bnds = [];
    base_inputs.inheritance14_bnds = [];
    base_inputs.inheritance26_bnds = [];

    base_inputs.ice_history_mode = 'multistage_piecewise';
    base_inputs.present_ice_surface_m = 0;       % present-relative datum
    base_inputs.site_elevation_m = -50;          % synthetic buried core-top elevation
    base_inputs.transect_type = 'vertical';

    base_inputs.lowstand_threshold_m = base_inputs.site_elevation_m;
    base_inputs.duration_policy = 'truncate_oldest';

    base_inputs.snow_depth_bnds = [];
    base_inputs.subaerial_erosion_bnds = [];
    base_inputs.subglacial_erosion_bnds = [];
    base_inputs.rock_density = rock_density;
    base_inputs.density_ice = 0.917;
    base_inputs.density_snow = 0.270;
    base_inputs.time_dependent_scaling = true;

    case_defs = define_lowstand_cases();
    MC_iterations = run_options.MC_iterations_per_case;

    cases = repmat(struct(), 1, numel(case_defs));

    for cc = 1:numel(case_defs)
        cdef = case_defs(cc);
        fprintf('  Building %s case with %d MC scenarios...\n', cdef.label, MC_iterations);

        model_inputs = base_inputs;
        model_inputs.start_time_bnds = cdef.start_time_bnds;
        model_inputs.min_ice_surface_m = cdef.min_ice_surface_m;
        model_inputs.max_ice_surface_m = cdef.max_ice_surface_m;
        model_inputs.stages = cdef.stages;

        truth_params = cdef.truth_params;
        truth_inputs = make_truth_inputs(model_inputs, truth_params);
        truth_history = make_ice_surface_history(truth_inputs, 1, model_interval);
        truth_metrics = summarise_ice_history_local(truth_history, model_inputs.lowstand_threshold_m);

        truth_result_original = evaluate_mc_icesurface_core(core_data_original, truth_inputs, model_interval);

        rel_unc.Be10 = 0.08;
        rel_unc.C14  = 0.10;
        rel_unc.Al26 = 0.09;
        synthetic_noise_scale = 0.20; % <1 keeps data close to truth for a clean synthetic demo

        [core_data_synthetic, synthetic_observation_table] = build_synthetic_core_data_from_truth( ...
            core_data_original, truth_result_original.bestfits_core, rel_unc, synthetic_noise_scale);

        truth_result_synthetic = evaluate_mc_icesurface_core(core_data_synthetic, truth_inputs, model_interval);

        mc_inputs = make_mc_ready_inputs(model_inputs, MC_iterations);
        mc_inputs.suppress_progress = false;

        bestfits_core = icesurface_core(core_data_synthetic, mc_inputs, ...
            model_interval, MC_iterations, []);

        MC_results = struct();
        MC_results.model_family = 'IceSurface';
        MC_results.model_type = 'icesurface';
        MC_results.inference_mode = 'Monte Carlo';
        MC_results.data_type = "core";
        MC_results.ice_history_mode = model_inputs.ice_history_mode;
        MC_results.model_interval = model_interval;
        MC_results.n_iterations = MC_iterations;
        MC_results.nuclides_modelled = model_inputs.nuclides;
        MC_results.fm_options = mc_inputs.fm_options;
        MC_results.core_data = core_data_synthetic;
        MC_results.bestfits_core = bestfits_core;
        MC_results.model_inputs = mc_inputs;
        MC_results = copy_random_fields_local(MC_results, mc_inputs);

        selection = select_mc_scenarios_core(MC_results, 25, 180);
        mc_products = build_mc_products_core(MC_results, selection.mask, ...
            model_interval, model_inputs.lowstand_threshold_m);

        prediction_summary = summarise_prediction_ensemble_core(MC_results, selection.mask);
        prediction_records = build_prediction_records_core( ...
            core_data_synthetic, prediction_summary, truth_result_synthetic.bestfits_core);

        cases(cc).label = cdef.label;
        cases(cc).short_label = cdef.short_label;
        cases(cc).colour = cdef.colour;
        cases(cc).model_inputs = model_inputs;
        cases(cc).truth.params = truth_params;
        cases(cc).truth.inputs = truth_inputs;
        cases(cc).truth.history = truth_history;
        cases(cc).truth.metrics = truth_metrics;
        cases(cc).truth.result_original = truth_result_original;
        cases(cc).truth.result_synthetic = truth_result_synthetic;
        cases(cc).synthetic.data.core = core_data_synthetic;
        cases(cc).synthetic.observation_table = synthetic_observation_table;
        cases(cc).synthetic.relative_uncertainty = rel_unc;
        cases(cc).synthetic.noise_scale = synthetic_noise_scale;
        cases(cc).MC_results = MC_results;
        cases(cc).MC_selection = selection;
        cases(cc).MC_products = mc_products;
        cases(cc).prediction_summary = prediction_summary;
        cases(cc).prediction_records = prediction_records;
    end

    figure_data = struct();
    figure_data.description = 'Figure 06 - core-only IceSurface lowstand synthetic';
    figure_data.inference_mode = 'Monte Carlo';
    figure_data.created_by = mfilename;
    figure_data.created_on = datestr(now);
    figure_data.model_interval_yr = model_interval;
    figure_data.scaling_model = scaling_model;
    figure_data.rock_density_g_cm3 = rock_density;
    figure_data.core_data_original = core_data_original;
    figure_data.cases = cases;

    figure_data.assumptions.vertical_datum = ...
        'Present-relative: present ice surface = 0 m; synthetic core top = -50 m.';
    figure_data.assumptions.lowstand_definition = ...
        'Lowstand/exposure is counted where ice-surface elevation is at or below the synthetic core-top elevation.';
    figure_data.assumptions.synthetic_data = ...
        'Example core sample geometry/metadata are used; measured concentrations are synthetic.';

    try_save_figure_data(data_file, figure_data);
end

function case_defs = define_lowstand_cases()

    case_defs = [];

    c = struct();
    c.label = 'Holocene lowstand';
    c.short_label = '2-4 ka';
    c.colour = [0.12 0.45 0.70];
    c.start_time_bnds = [20 45];
    c.min_ice_surface_m = -110;
    c.max_ice_surface_m = 330;
    c.stages = repmat(struct(), 1, 4);

    c.stages(1).type = 'thickening';  % backwards: present cover to lowstand
    c.stages(1).duration_bnds = [1 3];
    c.stages(1).delta_bnds = [50 90];

    c.stages(2).type = 'constant';    % lowstand, core top exposed
    c.stages(2).duration_bnds = [1 4];

    c.stages(3).type = 'thinning';    % backwards: lowstand to older highstand
    c.stages(3).duration_bnds = [2 6];
    c.stages(3).delta_bnds = [250 360];

    c.stages(4).type = 'constant';    % older high-cover background
    c.stages(4).duration_bnds = [10 40];

    c.truth_params = struct();
    c.truth_params.start_time_ka = 30;
    c.truth_params.stage1_duration_ka = 2;
    c.truth_params.stage1_delta_m = 70;
    c.truth_params.stage2_duration_ka = 2;
    c.truth_params.stage3_duration_ka = 4;
    c.truth_params.stage3_delta_m = 320;
    c.truth_params.stage4_duration_ka = 22;

    case_defs = c;

    c = struct();
    c.label = '121-125 ka lowstand';
    c.short_label = '121-125 ka';
    c.colour = [0.45 0.25 0.65];
    c.start_time_bnds = [130 150];
    c.min_ice_surface_m = -110;
    c.max_ice_surface_m = 380;
    c.stages = repmat(struct(), 1, 6);

    c.stages(1).type = 'thinning';    % present to older highstand
    c.stages(1).duration_bnds = [8 18];
    c.stages(1).delta_bnds = [250 360];

    c.stages(2).type = 'constant';    % long high-cover interval
    c.stages(2).duration_bnds = [90 110];

    c.stages(3).type = 'thickening';  % backwards: highstand to old lowstand
    c.stages(3).duration_bnds = [4 10];
    c.stages(3).delta_bnds = [320 420];

    c.stages(4).type = 'constant';    % old lowstand, core top exposed
    c.stages(4).duration_bnds = [2 6];

    c.stages(5).type = 'thinning';    % backwards: old lowstand to highstand
    c.stages(5).duration_bnds = [4 10];
    c.stages(5).delta_bnds = [320 420];

    c.stages(6).type = 'constant';    % older high-cover background
    c.stages(6).duration_bnds = [5 15];

    c.truth_params = struct();
    c.truth_params.start_time_ka = 140;
    c.truth_params.stage1_duration_ka = 12;
    c.truth_params.stage1_delta_m = 300;
    c.truth_params.stage2_duration_ka = 103;
    c.truth_params.stage3_duration_ka = 6;
    c.truth_params.stage3_delta_m = 370;
    c.truth_params.stage4_duration_ka = 4;
    c.truth_params.stage5_duration_ka = 6;
    c.truth_params.stage5_delta_m = 370;
    c.truth_params.stage6_duration_ka = 9;

    case_defs(2) = c;
end

function truth_inputs = make_truth_inputs(model_inputs, truth_params)
    truth_inputs = model_inputs;
    truth_inputs.rand_start_t = truth_params.start_time_ka;

    for ss = 1:numel(truth_inputs.stages)
        duration_field = sprintf('stage%d_duration_ka', ss);
        delta_field = sprintf('stage%d_delta_m', ss);
        rate_field = sprintf('stage%d_rate_mka', ss);

        if isfield(truth_params, duration_field)
            truth_inputs.stages(ss).duration_ka = truth_params.(duration_field);
        end
        if isfield(truth_params, delta_field)
            truth_inputs.stages(ss).delta_m = truth_params.(delta_field);
        end
        if isfield(truth_params, rate_field)
            truth_inputs.stages(ss).rate_mka = truth_params.(rate_field);
        end
    end

    truth_inputs.suppress_progress = true;
    truth_inputs.fm_options = make_forward_model_options_local(truth_inputs);
end

function mc_inputs = make_mc_ready_inputs(model_inputs, n_iterations)
    mc_inputs = model_inputs;

    if isfield(mc_inputs, 'start_time_bnds') && ~isempty(mc_inputs.start_time_bnds)
        mc_inputs.rand_start_t = param_rand_gen( ...
            mc_inputs.start_time_bnds(1), mc_inputs.start_time_bnds(2), n_iterations);
    end

    for ss = 1:numel(mc_inputs.stages)
        if isfield(mc_inputs.stages(ss), 'duration_bnds') && ~isempty(mc_inputs.stages(ss).duration_bnds)
            b = mc_inputs.stages(ss).duration_bnds;
            mc_inputs.stages(ss).duration_ka = param_rand_gen(b(1), b(2), n_iterations);
        end
        if isfield(mc_inputs.stages(ss), 'rate_bnds') && ~isempty(mc_inputs.stages(ss).rate_bnds)
            b = mc_inputs.stages(ss).rate_bnds;
            mc_inputs.stages(ss).rate_mka = param_rand_gen(b(1), b(2), n_iterations);
        end
        if isfield(mc_inputs.stages(ss), 'delta_bnds') && ~isempty(mc_inputs.stages(ss).delta_bnds)
            b = mc_inputs.stages(ss).delta_bnds;
            mc_inputs.stages(ss).delta_m = param_rand_gen(b(1), b(2), n_iterations);
        end
    end

    mc_inputs.fm_options = make_forward_model_options_local(mc_inputs);
end

function fm_options = make_forward_model_options_local(inputs)
    if exist('infer_fm_options', 'file') == 2
        fm_options = infer_fm_options(inputs);
    else
        fm_options = struct();
        if isfield(inputs, 'time_dependent_scaling') && ~isempty(inputs.time_dependent_scaling)
            fm_options.time_dependent_scaling = logical(inputs.time_dependent_scaling);
        else
            fm_options.time_dependent_scaling = false;
        end
        fm_options.time_dependent_erosion = false;
    end

    fm_options.time_dependent_cover = true;
    fm_options.use_full_intervals = true;
end

function scenario_result = evaluate_mc_icesurface_core(core_data, inputs, model_interval)
    core_bestfits = icesurface_core(core_data, inputs, model_interval, 1, []);

    scenario_result = struct();
    scenario_result.model_family = 'IceSurface';
    scenario_result.data_type = 'core';
    scenario_result.bestfits_core = core_bestfits;
end

function [core_data_synthetic, obs_table] = build_synthetic_core_data_from_truth( ...
    core_data_original, truth_bestfits_core, rel_unc, noise_scale)

    core_data_synthetic = inject_synthetic_predictions( ...
        core_data_original, truth_bestfits_core, rel_unc, noise_scale);
    obs_table = collect_observation_table_core(core_data_synthetic);
end

function data_out = inject_synthetic_predictions(data_in, bestfits, rel_unc, noise_scale)
    data_out = data_in;
    specs = nuclide_specs();

    for ii = 1:numel(data_out)
        for jj = 1:numel(specs)
            sp = specs(jj);

            if ~isfield(data_out{ii}, sp.flag_field) || data_out{ii}.(sp.flag_field) ~= 1
                continue;
            end
            if ~isfield(bestfits, sp.pred_field)
                continue;
            end

            pred_values = bestfits.(sp.pred_field);
            if numel(pred_values) < ii
                continue;
            end

            pred = pred_values(ii);
            if ~isfinite(pred) || pred <= 0
                continue;
            end

            rel = sp_rel_unc(rel_unc, sp.key);
            multiplier = 1 + noise_scale .* rel .* randn();
            multiplier = max(multiplier, 0.05);

            obs = pred .* multiplier;
            sigma = max(abs(pred) .* rel, eps);

            data_out{ii}.(sp.N_field) = obs;
            data_out{ii}.(sp.dN_field) = sigma;
        end
    end
end

function u = sp_rel_unc(rel_unc, key)
    if isfield(rel_unc, key)
        u = rel_unc.(key);
    else
        error('Missing relative uncertainty field: %s', key);
    end
end

function specs = nuclide_specs()
    specs = struct( ...
        'label', {'10Be', '14C', '26Al'}, ...
        'key', {'Be10', 'C14', 'Al26'}, ...
        'flag_field', {'nuclide10', 'nuclide14', 'nuclide26'}, ...
        'N_field', {'N10', 'N14', 'N26'}, ...
        'dN_field', {'dN10', 'dN14', 'dN26'}, ...
        'pred_field', {'predN_10', 'predN_14', 'predN_26'}, ...
        'summary_field', {'N10', 'N14', 'N26'});
end

function obs_table = collect_observation_table_core(core_data)
    records = struct('group', {}, 'sample_index', {}, 'sample_name', {}, ...
        'nuclide', {}, 'N', {}, 'dN', {});
    records = append_observation_records(records, core_data, 'core');

    if isempty(records)
        obs_table = table();
    else
        obs_table = struct2table(records);
    end
end

function records = append_observation_records(records, data_group, group_label)
    specs = nuclide_specs();

    for ii = 1:numel(data_group)
        s = data_group{ii};
        sample_name = get_sample_name(s, ii);

        for jj = 1:numel(specs)
            sp = specs(jj);
            if isfield(s, sp.flag_field) && s.(sp.flag_field) == 1 && ...
                    isfield(s, sp.N_field) && isfield(s, sp.dN_field) && ...
                    isfinite(s.(sp.N_field)) && isfinite(s.(sp.dN_field))
                rec = struct();
                rec.group = group_label;
                rec.sample_index = ii;
                rec.sample_name = sample_name;
                rec.nuclide = sp.label;
                rec.N = s.(sp.N_field);
                rec.dN = s.(sp.dN_field);
                records(end+1) = rec;
            end
        end
    end
end

function selection = select_mc_scenarios_core(MC_results, min_required, fallback_target)
    if nargin < 2 || isempty(min_required)
        min_required = 20;
    end
    if nargin < 3 || isempty(fallback_target)
        fallback_target = 180;
    end

    n = MC_results.n_iterations;
    bestfits = MC_results.bestfits_core;

    primary_mask = false(1, n);
    if isfield(bestfits, 'accepted_all')
        primary_mask = logical(bestfits.accepted_all);
    elseif isfield(bestfits, 'accepted_1014')
        primary_mask = logical(bestfits.accepted_1014);
    elseif isfield(bestfits, 'consistent_1014')
        primary_mask = logical(bestfits.consistent_1014);
    end

    primary_mask = primary_mask(:)';
    n_primary = nnz(primary_mask);

    selection = struct();
    selection.primary_mask = primary_mask;
    selection.n_primary_accepted = n_primary;

    if n_primary >= min_required
        selection.mask = primary_mask;
        selection.method = 'accepted_all';
        selection.description = sprintf('%d MC scenarios accepted using core accepted_all.', n_primary);
        selection.title_label = 'Accepted MC histories';
        return;
    end

    score = get_ranking_score(bestfits);
    finite = isfinite(score);
    if ~any(finite)
        error('Could not select MC scenarios: no accepted scenarios and no finite ranking score.');
    end

    score(~finite) = Inf;
    [~, order] = sort(score, 'ascend');
    k = min([max(fallback_target, min_required), numel(order), nnz(isfinite(score))]);

    mask = false(1, n);
    mask(order(1:k)) = true;

    selection.mask = mask;
    selection.method = 'best_chi2_fallback';
    selection.description = sprintf(['Only %d scenarios passed accepted_all; ', ...
        'using the best %d scenarios ranked by core fit for plotting.'], ...
        n_primary, nnz(mask));
    selection.title_label = 'Best-fitting MC histories';
end

function score = get_ranking_score(bestfits)
    candidates = {'chi2_all', 'rchi2_all', 'chi2_1014', 'rchi2_1014', ...
        'logL_all', 'misfit_1014', 'misfit_1026'};

    for ii = 1:numel(candidates)
        f = candidates{ii};
        if isfield(bestfits, f) && any(isfinite(bestfits.(f)))
            raw = bestfits.(f);
            raw = raw(:)';
            if startsWith(f, 'logL')
                score = -raw;
            else
                score = raw;
            end
            return
        end
    end

    error('No recognised ranking field found in bestfits.');
end

function mc_products = build_mc_products_core(MC_results, selected_mask, model_interval, lowstand_threshold_m)
    selected_idx = find(selected_mask(:));
    if isempty(selected_idx)
        error('No MC scenarios selected for Figure 06 plotting.');
    end

    mc_inputs = MC_results.model_inputs;
    score = get_ranking_score(MC_results.bestfits_core);
    selected_score = score(selected_idx);
    [~, best_local] = min(selected_score);
    best_idx = selected_idx(best_local);

    history_positions = representative_indices(numel(selected_idx), min(180, numel(selected_idx)));
    history_idx = selected_idx(history_positions);

    metric_positions = representative_indices(numel(selected_idx), min(5000, numel(selected_idx)));
    metric_idx = selected_idx(metric_positions);

    histories = cell(numel(history_idx), 1);
    for ii = 1:numel(history_idx)
        histories{ii} = make_ice_surface_history(mc_inputs, history_idx(ii), model_interval);
    end

    metrics = initialise_metric_struct(numel(metric_idx));
    for ii = 1:numel(metric_idx)
        h = make_ice_surface_history(mc_inputs, metric_idx(ii), model_interval);
        m = summarise_ice_history_local(h, lowstand_threshold_m);

        metrics.minimum_ice_surface_m(ii) = m.minimum_ice_surface_m;
        metrics.time_of_minimum_ka(ii) = m.time_of_minimum_ka;
        metrics.lowstand_duration_ka(ii) = m.lowstand_duration_ka;
    end

    envelope = summarise_history_envelope(mc_inputs, metric_idx, model_interval);

    best_history = make_ice_surface_history(mc_inputs, best_idx, model_interval);
    best_metrics = summarise_ice_history_local(best_history, lowstand_threshold_m);

    mc_products = struct();
    mc_products.selected_indices = selected_idx;
    mc_products.history_sample_indices = history_idx;
    mc_products.metric_indices = metric_idx;
    mc_products.history_samples = histories;
    mc_products.metrics = metrics;
    mc_products.history_envelope = envelope;
    mc_products.best.index = best_idx;
    mc_products.best.history = best_history;
    mc_products.best.metrics = best_metrics;
    mc_products.best.score = score(best_idx);
end

function metrics = initialise_metric_struct(n)
    metrics = struct();
    metrics.minimum_ice_surface_m = nan(n, 1);
    metrics.time_of_minimum_ka = nan(n, 1);
    metrics.lowstand_duration_ka = nan(n, 1);
end

function idx = representative_indices(n, k)
    if n <= 0 || k <= 0
        idx = [];
        return;
    end
    k = min(k, n);
    idx = unique(round(linspace(1, n, k)));
    idx = idx(:);
end

function metrics = summarise_ice_history_local(ice_history, lowstand_threshold_m)
    t_ka = ice_history.time(:) ./ 1000;
    z = ice_history.ice_surface_m(:);

    [z_min, min_idx] = min(z);
    metrics.minimum_ice_surface_m = z_min;
    metrics.time_of_minimum_ka = t_ka(min_idx);
    metrics.maximum_ice_surface_m = max(z);

    if isfield(ice_history, 'ice_surface_interval_m') && ...
            isfield(ice_history, 'interval_time') && isfield(ice_history, 'time_mid')
        zi = ice_history.ice_surface_interval_m(:);
        dt_ka = ice_history.interval_time(:) ./ 1000;
        tm_ka = ice_history.time_mid(:) ./ 1000;

        n = min([numel(zi), numel(dt_ka), numel(tm_ka)]);
        zi = zi(1:n);
        dt_ka = dt_ka(1:n);
        tm_ka = tm_ka(1:n);

        low = zi <= lowstand_threshold_m & isfinite(dt_ka) & dt_ka > 0;
        metrics.lowstand_duration_ka = sum(dt_ka(low));

        if any(low)
            metrics.lowstand_start_ka = max(tm_ka(low));
            metrics.lowstand_end_ka = min(tm_ka(low));
        else
            metrics.lowstand_start_ka = NaN;
            metrics.lowstand_end_ka = NaN;
        end
    else
        low = z <= lowstand_threshold_m;
        if any(low)
            t_sorted = sort(t_ka(:));
            if numel(t_sorted) > 1
                dt_ka = median(diff(t_sorted));
            else
                dt_ka = 0;
            end
            metrics.lowstand_duration_ka = sum(low) .* dt_ka;
            metrics.lowstand_start_ka = max(t_ka(low));
            metrics.lowstand_end_ka = min(t_ka(low));
        else
            metrics.lowstand_duration_ka = 0;
            metrics.lowstand_start_ka = NaN;
            metrics.lowstand_end_ka = NaN;
        end
    end
end

function envelope = summarise_history_envelope(mc_inputs, scenario_idx, model_interval)
    max_time_ka = mc_inputs.start_time_bnds(2);
    time_grid_ka = 0:(model_interval ./ 1000):max_time_ka;
    if time_grid_ka(end) < max_time_ka
        time_grid_ka(end+1) = max_time_ka;
    end

    Z = nan(numel(scenario_idx), numel(time_grid_ka));
    for ii = 1:numel(scenario_idx)
        h = make_ice_surface_history(mc_inputs, scenario_idx(ii), model_interval);
        t = h.time(:) ./ 1000;
        z = h.ice_surface_m(:);

        [t_sorted, order] = sort(t);
        z_sorted = z(order);
        [t_unique, ia] = unique(t_sorted, 'stable');
        z_unique = z_sorted(ia);

        Z(ii, :) = interp1(t_unique, z_unique, time_grid_ka, 'linear', NaN);
    end

    envelope.time_ka = time_grid_ka;
    envelope.p025 = percentile_columns_omitnan(Z, 2.5);
    envelope.p160 = percentile_columns_omitnan(Z, 16);
    envelope.p500 = percentile_columns_omitnan(Z, 50);
    envelope.p840 = percentile_columns_omitnan(Z, 84);
    envelope.p975 = percentile_columns_omitnan(Z, 97.5);
end

function q = percentile_columns_omitnan(X, p)
    q = nan(1, size(X, 2));
    for jj = 1:size(X, 2)
        vals = X(:, jj);
        vals = vals(isfinite(vals));
        if ~isempty(vals)
            q(jj) = percentile_local(vals, p);
        end
    end
end

function q = percentile_local(x, p)
    x = sort(x(:));
    n = numel(x);
    if n == 0
        q = NaN;
        return;
    elseif n == 1
        q = x;
        return;
    end

    pos = 1 + (n - 1) .* p ./ 100;
    lo = floor(pos);
    hi = ceil(pos);
    if lo == hi
        q = x(lo);
    else
        q = x(lo) + (pos - lo) .* (x(hi) - x(lo));
    end
end

function prediction_summary = summarise_prediction_ensemble_core(MC_results, selected_mask)
    specs = nuclide_specs();
    prediction_summary = struct();
    bestfits = MC_results.bestfits_core;

    for jj = 1:numel(specs)
        sp = specs(jj);
        if isfield(bestfits, sp.pred_field)
            X = bestfits.(sp.pred_field);
            X = X(selected_mask(:), :);
            prediction_summary.(sp.summary_field).median = percentile_columns_omitnan(X, 50);
            prediction_summary.(sp.summary_field).p025 = percentile_columns_omitnan(X, 2.5);
            prediction_summary.(sp.summary_field).p975 = percentile_columns_omitnan(X, 97.5);
        else
            prediction_summary.(sp.summary_field).median = [];
            prediction_summary.(sp.summary_field).p025 = [];
            prediction_summary.(sp.summary_field).p975 = [];
        end
    end
end

function records = build_prediction_records_core(core_data, prediction_summary, truth_bestfits)
    records = struct('group', {}, 'sample_index', {}, 'sample_name', {}, ...
        'nuclide', {}, 'obs', {}, 'sigma', {}, ...
        'truth_pred', {}, 'mc_median', {}, 'mc_low', {}, 'mc_high', {});
    records = append_prediction_records(records, core_data, ...
        prediction_summary, truth_bestfits, 'core');
end

function records = append_prediction_records(records, data_group, summary_group, bestfits, group_label)
    specs = nuclide_specs();

    for ii = 1:numel(data_group)
        s = data_group{ii};
        sample_name = get_sample_name(s, ii);

        for jj = 1:numel(specs)
            sp = specs(jj);

            if ~isfield(s, sp.flag_field) || s.(sp.flag_field) ~= 1
                continue;
            end
            if ~isfield(s, sp.N_field) || ~isfield(s, sp.dN_field)
                continue;
            end
            if ~isfinite(s.(sp.N_field)) || ~isfinite(s.(sp.dN_field))
                continue;
            end
            if ~isfield(summary_group, sp.summary_field)
                continue;
            end
            summ = summary_group.(sp.summary_field);
            if isempty(summ.median) || numel(summ.median) < ii
                continue;
            end

            truth_pred = NaN;
            if isfield(bestfits, sp.pred_field)
                truth_values = bestfits.(sp.pred_field);
                if numel(truth_values) >= ii
                    truth_pred = truth_values(ii);
                end
            end

            rec = struct();
            rec.group = group_label;
            rec.sample_index = ii;
            rec.sample_name = sample_name;
            rec.nuclide = sp.label;
            rec.obs = s.(sp.N_field);
            rec.sigma = s.(sp.dN_field);
            rec.truth_pred = truth_pred;
            rec.mc_median = summ.median(ii);
            rec.mc_low = summ.p025(ii);
            rec.mc_high = summ.p975(ii);

            records(end+1) = rec;
        end
    end
end

function sample_name = get_sample_name(sample_struct, idx)
    if isfield(sample_struct, 'sample_name')
        sample_name = char(sample_struct.sample_name);
    elseif isfield(sample_struct, 'name')
        sample_name = char(sample_struct.name);
    else
        sample_name = sprintf('sample_%02d', idx);
    end
end

function MC_results = copy_random_fields_local(MC_results, mc_inputs)
    f = fieldnames(mc_inputs);
    for ii = 1:numel(f)
        if startsWith(f{ii}, 'rand_')
            MC_results.(f{ii}) = mc_inputs.(f{ii});
        end
    end

    if isfield(mc_inputs, 'stages')
        for ss = 1:numel(mc_inputs.stages)
            stage_fields = fieldnames(mc_inputs.stages(ss));
            for ff = 1:numel(stage_fields)
                name = stage_fields{ff};
                if isnumeric(mc_inputs.stages(ss).(name)) && ~isscalar(mc_inputs.stages(ss).(name))
                    out_name = sprintf('stage%d_%s', ss, name);
                    MC_results.(out_name) = mc_inputs.stages(ss).(name);
                end
            end
        end
    end
end

function try_save_figure_data(data_file, figure_data)
    try
        save(data_file, 'figure_data', '-v7.3');
    catch
        warning('Could not save with -v7.3; falling back to default MAT format.');
        save(data_file, 'figure_data');
    end
end

function fig = plot_figure06(figure_data)
    colours = figure06_colours();

    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 27 18]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax = nexttile(tl, 1, [1 2]);
    hold(ax, 'on');

    best_handles = gobjects(numel(figure_data.cases), 1);
    truth_handles = gobjects(numel(figure_data.cases), 1);

    for cc = 1:numel(figure_data.cases)
        c = figure_data.cases(cc);
        fill_history_interval(ax, c.MC_products.history_envelope, lighten_colour(c.colour, 0.65), 0.35);
        plot_history_samples(ax, c.MC_products.history_samples, lighten_colour(c.colour, 0.78));
    end
    for cc = 1:numel(figure_data.cases)
        c = figure_data.cases(cc);
        truth_handles(cc) = plot_ice_history(ax, c.truth.history, c.colour, 2.6, '--');
        best_handles(cc) = plot_ice_history(ax, c.MC_products.best.history, c.colour, 2.0, '-');
    end


    yline(ax, 0, ':', 'Present ice surface', ...
        'Color', [0.45 0.45 0.45], 'LabelHorizontalAlignment', 'left');
    yline(ax, figure_data.cases(1).model_inputs.site_elevation_m, '--', ...
        'Core-top surface', 'Color', [0.20 0.20 0.20], ...
        'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom');

    max_t = max(arrayfun(@(c) c.model_inputs.start_time_bnds(2), figure_data.cases));
    min_z = min(arrayfun(@(c) c.model_inputs.min_ice_surface_m, figure_data.cases)) - 15;
    max_z = max(arrayfun(@(c) c.model_inputs.max_ice_surface_m, figure_data.cases)) + 15;

    set(ax, 'XLim', [0 max_t], 'YLim', [min_z max_z]);
    grid(ax, 'on');
    box(ax, 'on');
    xlabel(ax, 'Time (ka)');
    ylabel(ax, 'Ice-surface elevation (m)');

    legend(ax, [truth_handles(:); best_handles(:)], ...
        {sprintf('Truth: %s', figure_data.cases(1).short_label), ...
         sprintf('Truth: %s', figure_data.cases(2).short_label), ...
         sprintf('Best MC: %s', figure_data.cases(1).short_label), ...
         sprintf('Best MC: %s', figure_data.cases(2).short_label)}, ...
         'Location', 'Best', 'Box', 'off', 'NumColumns', 2);

    ax = nexttile(tl, 3);
    hold(ax, 'on');
    plot_minimum_timing_panel(ax, figure_data, max_t);

    ax = nexttile(tl, 4);
    hold(ax, 'on');
    plot_nuclide_fingerprint_panel(ax, figure_data, colours);

    set(findall(fig, '-property', 'FontName'), 'FontName', 'Arial');
    set(findall(fig, '-property', 'FontSize'), 'FontSize', 12);
end

function plot_minimum_timing_panel(ax, figure_data, max_t)
    n_cases = numel(figure_data.cases);

    for cc = 1:n_cases
        c = figure_data.cases(cc);
        y = n_cases - cc + 1;

        t = c.MC_products.metrics.time_of_minimum_ka(:);
        t = t(isfinite(t));

        if ~isempty(t)
            jitter = deterministic_jitter(numel(t), 0.10);
            plot(ax, t, y + jitter, '.', ...
                'Color', lighten_colour(c.colour, 0.45), 'MarkerSize', 7);

            q05 = percentile_local(t, 5);
            q50 = percentile_local(t, 50);
            q95 = percentile_local(t, 95);
            line(ax, [q05 q95], [y y], 'Color', c.colour, 'LineWidth', 2.2);
            plot(ax, q50, y, 'o', 'Color', c.colour, ...
                'MarkerFaceColor', c.colour, 'MarkerSize', 5);
        end

        plot(ax, c.truth.metrics.time_of_minimum_ka, y, 'p', ...
            'Color', c.colour, 'MarkerFaceColor', c.colour, ...
            'MarkerSize', 11);
        plot(ax, c.MC_products.best.metrics.time_of_minimum_ka, y, 'd', ...
            'Color', c.colour, 'MarkerFaceColor', 'w', ...
            'MarkerSize', 7, 'LineWidth', 1.1);
    end

    set(ax, 'XLim', [0 max_t], ...
        'YLim', [0.4 n_cases + 0.6], ...
        'YTick', 1:n_cases, ...
        'YTickLabel', {figure_data.cases(n_cases:-1:1).short_label});
    grid(ax, 'on');
    box(ax, 'on');
    xlabel(ax, 'Time of minimum ice surface (ka)');
    %ylabel(ax, 'Synthetic lowstand case');

    h_dist = plot(ax, NaN, NaN, '.', 'Color', [0.35 0.35 0.35], 'MarkerSize', 12);
    h_med = plot(ax, NaN, NaN, 'o', 'Color', [0 0 0], 'MarkerFaceColor', [0 0 0]);
    h_truth = plot(ax, NaN, NaN, 'p', 'Color', [0 0 0], 'MarkerFaceColor', [0 0 0]);
    h_best = plot(ax, NaN, NaN, 'd', 'Color', [0 0 0], 'MarkerFaceColor', 'w');

    legend(ax, [h_dist h_med h_truth h_best], ...
        {'Accepted MC', 'MC median', 'Truth', 'Best MC'}, ...
        'Location', 'best', 'Box', 'off');
end

function plot_nuclide_fingerprint_panel(ax, figure_data, colours)

    nuclides = {'10Be', '14C', '26Al'};
    offsets = linspace(-0.12, 0.12, max(2, numel(figure_data.cases)));

    plotted_any = false;
    marker_handles = gobjects(0);
    marker_labels = {};

    for cc = 1:numel(figure_data.cases)
        c = figure_data.cases(cc);
        recs = select_fingerprint_records_for_case(c.prediction_records, nuclides);

        if isempty(recs)
            continue;
        end

        x_offset = offsets(cc);
        for jj = 1:numel(nuclides)
            idx = find(strcmp({recs.nuclide}, nuclides{jj}), 1, 'first');
            if isempty(idx)
                continue;
            end

            r = recs(idx);
            x_syn = jj + x_offset - 0.025;
            x_mc = jj + x_offset + 0.025;

            ylo = max(r.obs - r.sigma, r.obs .* 0.05);
            yhi = r.obs + r.sigma;
            line(ax, [x_syn x_syn], [ylo yhi], ...
                'Color', c.colour, 'LineWidth', 0.9);
            plot(ax, x_syn, r.obs, 's', ...
                'Color', c.colour, 'MarkerFaceColor', 'w', ...
                'MarkerSize', 5, 'LineWidth', 1.0);

            if isfinite(r.mc_low) && isfinite(r.mc_high) && r.mc_high > r.mc_low
                line(ax, [x_mc x_mc], [r.mc_low r.mc_high], ...
                    'Color', lighten_colour(c.colour, 0.30), 'LineWidth', 1.0);
            end
            plot(ax, x_mc, r.mc_median, 'o', ...
                'Color', c.colour, 'MarkerFaceColor', c.colour, ...
                'MarkerSize', 5);

            plotted_any = true;
        end

        marker_handles(end+1) = plot(ax, NaN, NaN, '-', ...
            'Color', c.colour, 'LineWidth', 1.6);
        marker_labels{end+1} = c.short_label;
    end

    if ~plotted_any
        text(ax, 0.5, 0.5, 'No paired active nuclide records available', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
        return;
    end

    h_syn = plot(ax, NaN, NaN, 's', 'Color', [0 0 0], ...
        'MarkerFaceColor', 'w', 'MarkerSize', 5);
    h_mc = plot(ax, NaN, NaN, 'o', 'Color', [0 0 0], ...
        'MarkerFaceColor', [0 0 0], 'MarkerSize', 5);

    set(ax, 'YScale', 'log', ...
        'XLim', [0.5 numel(nuclides) + 0.5], ...
        'XTick', 1:numel(nuclides), ...
        'XTickLabel', {'^{10}Be', '^{14}C', '^{26}Al'});
    grid(ax, 'on');
    box(ax, 'on');
    %xlabel(ax, 'Nuclide');
    ylabel(ax, 'Concentration (atoms g^{-1})');

    legend(ax, [marker_handles(:)' h_syn h_mc], ...
        [marker_labels {'Synthetic measured', 'MC median'}], ...
        'Location', 'best', 'Box', 'off');
end

function recs = select_fingerprint_records_for_case(records, nuclides)
    recs = struct('group', {}, 'sample_index', {}, 'sample_name', {}, ...
        'nuclide', {}, 'obs', {}, 'sigma', {}, ...
        'truth_pred', {}, 'mc_median', {}, 'mc_low', {}, 'mc_high', {});

    if isempty(records)
        return;
    end

    common_idx = [];
    for jj = 1:numel(nuclides)
        mask = strcmp({records.nuclide}, nuclides{jj});
        these_idx = [records(mask).sample_index];
        if isempty(these_idx)
            common_idx = [];
            break;
        end
        if jj == 1
            common_idx = these_idx;
        else
            common_idx = intersect(common_idx, these_idx);
        end
    end

    if ~isempty(common_idx)
        selected_sample = min(common_idx);
    else
        selected_sample = NaN;
    end

    for jj = 1:numel(nuclides)
        mask = strcmp({records.nuclide}, nuclides{jj});
        if isfinite(selected_sample)
            mask = mask & [records.sample_index] == selected_sample;
        end

        idx = find(mask, 1, 'first');
        if isempty(idx)
            idx = find(strcmp({records.nuclide}, nuclides{jj}), 1, 'first');
        end

        if ~isempty(idx)
            recs(end+1) = records(idx);
        end
    end
end

function jitter = deterministic_jitter(n, amplitude)
    if n <= 0
        jitter = [];
        return;
    end
    idx = (1:n)';
    jitter = amplitude .* sin(idx .* 1.61803398875);
end

function colours = figure06_colours()
    colours.Be10 = [0.15 0.36 0.74];
    colours.C14 = [0.80 0.20 0.18];
    colours.Al26 = [0.90 0.55 0.12];
end

function h = plot_ice_history(ax, ice_history, colour, line_width, line_style)
    if nargin < 5 || isempty(line_style)
        line_style = '-';
    end
    h = plot(ax, ice_history.time ./ 1000, ice_history.ice_surface_m, line_style, ...
        'Color', colour, 'LineWidth', line_width);
end

function plot_history_samples(ax, histories, colour)
    for ii = 1:numel(histories)
        h = histories{ii};
        if isempty(h)
            continue;
        end
        plot(ax, h.time ./ 1000, h.ice_surface_m, '-', ...
            'Color', colour, 'LineWidth', 0.35);
    end
end

function h = fill_history_interval(ax, envelope, colour, alpha_value)
    t = envelope.time_ka;
    h = fill_between(ax, t, envelope.p025, envelope.p975, colour, alpha_value);
end

function h = fill_between(ax, x, y_low, y_high, colour, alpha_value)
    ok = isfinite(x) & isfinite(y_low) & isfinite(y_high);
    if ~any(ok)
        h = plot(ax, NaN, NaN, 's', 'Color', colour, ...
            'MarkerFaceColor', colour, 'LineStyle', 'none');
        return;
    end

    x = x(ok);
    y_low = y_low(ok);
    y_high = y_high(ok);

    h = fill(ax, [x fliplr(x)], [y_low fliplr(y_high)], colour, ...
        'EdgeColor', 'none', 'FaceAlpha', alpha_value);
end

function c = lighten_colour(c0, amount)
    c = c0 + (1 - c0) .* amount;
    c = min(max(c, 0), 1);
end
