%% Function to set up and run model for Figure 08
% Demonstration of the iceHIST model suite.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu

function varargout = paperfig_fig08_helper(action, varargin)

switch lower(char(action))
    case 'required_functions'
        varargout{1} = { 'get_data_101426', 'get_pars', 'prepare_model_data_for_forward', 'evaluate_imported_icesurface_ensemble', 'icesurface_transect' };
    case 'build'
        [varargout{1:nargout}] = build_figure08_data(varargin{:});
    case 'plot'
        varargout{1} = plot_figure08(varargin{:});
    otherwise
        error('Unknown helper action: %s', action);
end

end


function [figure_data, ensemble_results] = build_figure08_data(data_file, run_options)

    fprintf('Building Figure 08 data with supplied imported ice-surface ensemble...\n');


    data_type = 'transect';

    core_input_name = fullfile('Measured_datasets', 'exampleCoreData_101426');
    transect_input_name = fullfile('Measured_datasets', 'exampleTransectData_101426');

    require_measured_dataset(core_input_name);
    require_measured_dataset(transect_input_name);

    scaling_model = 'LSDn';      % front-end default for this model
    rock_density = 2.7;        % g cm^-3
    prod_max_depth = 1000;     % m
    production_rates = [];     % use model defaults

    model_interval = 1000;     % yr

    imported_history_file = find_imported_history_file();
    S = load(imported_history_file);

    if isfield(S, 'imported_ice_surface')
        imported_ice_surface = S.imported_ice_surface;
    elseif isfield(S, 'ice_surface_history')
        imported_ice_surface = S.ice_surface_history;
    else
        error('Imported history file must contain imported_ice_surface or ice_surface_history.');
    end

    fprintf('  Imported ensemble file: %s\n', imported_history_file);
    fprintf('  Imported ensemble members: %d\n', count_imported_members(imported_ice_surface));


    core_data = get_data_101426(core_input_name);
    core_data = get_pars(core_data, scaling_model, ...
        prod_max_depth .* 100 .* rock_density, production_rates);

    transect_data = get_data_101426(transect_input_name);
    transect_data = get_pars(transect_data, scaling_model, ...
        prod_max_depth .* 100 .* rock_density, production_rates);

    model_data = struct();
    model_data.core = core_data;
    model_data.transect = transect_data;


    inputsMC = struct();
    inputsMC.nuclides = ["10Be", "14C", "26Al"];

    inputsMC.ice_history_mode = 'imported';
    inputsMC.imported_ice_surface = imported_ice_surface;

    inputsMC.site_elevation_m = [];
    inputsMC.sample_positions_m = [];
    inputsMC.transect_type = 'vertical';

    inputsMC.imported_interp_method = 'linear';
    inputsMC.imported_youngest_policy = 'extend';
    inputsMC.imported_oldest_policy = 'error';

    inputsMC.start_time_ka = [];

    inputsMC.acceptance_mode = 'likelihood';
    inputsMC.combine_mode = 'all';
    inputsMC.time_dependent_scaling = true;

    inputsMC.initial_inventory_mode = 'zero';
    inputsMC.inheritance10_bnds = [];
    inputsMC.inheritance14_bnds = [];
    inputsMC.inheritance26_bnds = [];

    inputsMC.snow_depth_bnds = [];
    inputsMC.subaerial_erosion_bnds = [];
    inputsMC.subglacial_erosion_bnds = [];


    eval_options = struct();
    eval_options.start_time_policy = 'common_oldest';
    eval_options.lowstand_threshold_m = 50;
    eval_options.store_member_results = true;


    ensemble_results = evaluate_imported_icesurface_ensemble_transect_via_wrapper( ...
        model_data, imported_ice_surface, inputsMC, model_interval, eval_options);


    if run_options.save_model_suite_reference_figure && ...
            exist('plot_imported_icesurface_ensemble_weights', 'file') == 2

        fprintf('Saving model-suite imported-ensemble diagnostic figure...\n');
        try
            plot_imported_icesurface_ensemble_weights( ...
                ensemble_results, 'Fig08_model_suite_imported_ensemble', ...
                fullfile(fileparts(data_file)));
        catch
            fprintf('  Figure could not be saved.\n');
        end

    end


    [time_grid_ka, history_matrix_m, member_names] = make_history_matrix(imported_ice_surface);

    weights = extract_weights_from_ensemble_results(ensemble_results, size(history_matrix_m, 2));
    member_weight = weights.member_weight;

    transect_fit = build_transect_fit_data( ...
        transect_data, inputsMC, imported_ice_surface, ...
        weights.rank_member_index, weights.member_weight, ...
        ensemble_results, model_interval, run_options);

    summary = struct();
    summary.q05 = weighted_quantile_columns(history_matrix_m, member_weight, 0.05);
    summary.q16 = weighted_quantile_columns(history_matrix_m, member_weight, 0.16);
    summary.q50 = weighted_quantile_columns(history_matrix_m, member_weight, 0.50);
    summary.q84 = weighted_quantile_columns(history_matrix_m, member_weight, 0.84);
    summary.q95 = weighted_quantile_columns(history_matrix_m, member_weight, 0.95);

    metrics = compute_imported_history_metrics( ...
        time_grid_ka, history_matrix_m, eval_options.lowstand_threshold_m);
    metrics = merge_model_lowstand_metrics(metrics, ensemble_results, ...
        size(history_matrix_m, 2));

    figure_data = struct();
    figure_data.model_settings = struct( ...
        'data_type', data_type, ...
        'core_input_name', core_input_name, ...
        'transect_input_name', transect_input_name, ...
        'scaling_model', scaling_model, ...
        'model_interval', model_interval, ...
        'requested_nuclides', cellstr(inputsMC.nuclides), ...
        'imported_history_file', imported_history_file, ...
        'lowstand_threshold_m_model', eval_options.lowstand_threshold_m);
    figure_data.ensemble = struct( ...
        'n_members', size(history_matrix_m, 2), ...
        'time_grid_ka', time_grid_ka, ...
        'history_matrix_m', history_matrix_m, ...
        'member_names', {member_names});
    figure_data.weights = weights;
    figure_data.summary = summary;
    figure_data.transect_fit = transect_fit;
    figure_data.metrics = metrics;

    save(data_file, ...
        'figure_data', 'ensemble_results', 'imported_ice_surface', ...
        'model_data', 'inputsMC', 'eval_options', 'run_options', '-v7.3');

end


function ensemble_results = evaluate_imported_icesurface_ensemble_transect_via_wrapper( ...
    model_data, imported_ice_surface, inputsMC, model_interval, eval_options)

    n_members = count_imported_members(imported_ice_surface);
    fprintf(['Evaluating %d imported ice-surface histories with the supported ', ...
        'core_transect wrapper, then rescoring transect samples only...\n'], n_members);

    eval_options.store_member_results = true;

    raw_results = evaluate_imported_icesurface_ensemble( ...
        'core_transect', model_data, inputsMC, model_interval, eval_options);

    try
        transect_forward_data = prepare_model_data_for_forward(model_data.transect, inputsMC.nuclides);
    catch
        try
            transect_forward_data = prepare_model_data_for_forward(model_data.transect);
        catch
            transect_forward_data = model_data.transect;
        end
    end

    logL_all = nan(n_members, 1);
    chi2_all = nan(n_members, 1);
    reduced_chi2_all = nan(n_members, 1);
    n_obs_all = zeros(n_members, 1);
    member_results = cell(n_members, 1);

    diagnostic_printed = false;

    for ii = 1:n_members
        bestfits_transect = extract_member_transect_bestfits(raw_results, ii);
        member_results{ii} = bestfits_transect;

        stats = transect_prediction_log_likelihood(transect_forward_data, bestfits_transect);

        logL_all(ii) = stats.logL;
        chi2_all(ii) = stats.chi2;
        reduced_chi2_all(ii) = stats.reduced_chi2;
        n_obs_all(ii) = stats.n_obs;

        if ~diagnostic_printed && (~isfinite(stats.logL) || stats.n_obs == 0)
            fprintf(['  Diagnostic: no finite transect-only likelihood could be ', ...
                'calculated for imported member %d.\n'], ii);
            print_raw_ensemble_diagnostic(raw_results, bestfits_transect);
            diagnostic_printed = true;
        end
    end

    finite = isfinite(logL_all);
    if ~any(finite)
        error(['No finite transect-only likelihoods were obtained from the ', ...
            'wrapper-assisted evaluation. The imported histories have been run, ', ...
            'but the figure script could not extract transect prediction fields ', ...
            'from the stored member results. Please inspect ', ...
            'fieldnames(ensemble_results.raw_results) and the first stored ', ...
            'member result to update extract_member_transect_bestfits().']);
    end

    posterior_weight = zeros(n_members, 1);
    rel_logL = logL_all(finite) - max(logL_all(finite));
    w = exp(rel_logL);
    if sum(w) > 0
        posterior_weight(finite) = w ./ sum(w);
    else
        posterior_weight(finite) = 1 ./ sum(finite);
    end

    member_index = (1:n_members)';
    [~, order] = sort(logL_all, 'descend');
    rank = nan(n_members, 1);
    rank(order) = (1:n_members)';

    ranked_table = table( ...
        member_index(order), ...
        rank(order), ...
        logL_all(order), ...
        logL_all(order), ...
        posterior_weight(order), ...
        chi2_all(order), ...
        reduced_chi2_all(order), ...
        n_obs_all(order), ...
        'VariableNames', { ...
        'member_index', 'rank', 'logL_all', 'log_likelihood', ...
        'posterior_weight', 'chi2', 'reduced_chi2', 'n_observations'});

    ensemble_results = raw_results;
    ensemble_results.data_type = 'transect';
    ensemble_results.model_family = 'IceSurface';
    ensemble_results.evaluation_path = 'core_transect wrapper with transect-only rescoring';
    ensemble_results.model_interval = model_interval;
    ensemble_results.n_members = n_members;
    ensemble_results.ranked_table = ranked_table;
    ensemble_results.logL_all = logL_all;
    ensemble_results.posterior_weight = posterior_weight;
    ensemble_results.chi2_all = chi2_all;
    ensemble_results.reduced_chi2_all = reduced_chi2_all;
    ensemble_results.n_observations = n_obs_all;
    ensemble_results.transect_data = transect_forward_data;
    ensemble_results.member_results = member_results;
    ensemble_results.raw_core_transect_results = raw_results;

end


function bestfits_transect = extract_member_transect_bestfits(raw_results, member_idx)

    bestfits_transect = [];

    if isempty(raw_results) || ~isstruct(raw_results)
        return
    end

    if isfield(raw_results, 'member_results')
        mr = raw_results.member_results;

        if iscell(mr) && numel(mr) >= member_idx
            bestfits_transect = extract_transect_from_member_struct(mr{member_idx});
            if ~isempty(bestfits_transect), return, end
        elseif isstruct(mr) && numel(mr) >= member_idx
            bestfits_transect = extract_transect_from_member_struct(mr(member_idx));
            if ~isempty(bestfits_transect), return, end
        end
    end

    candidate_containers = {'results', 'member', 'members', 'ensemble_members'};
    for cc = 1:numel(candidate_containers)
        cname = candidate_containers{cc};
        if isfield(raw_results, cname)
            C = raw_results.(cname);
            if iscell(C) && numel(C) >= member_idx
                bestfits_transect = extract_transect_from_member_struct(C{member_idx});
            elseif isstruct(C) && numel(C) >= member_idx
                bestfits_transect = extract_transect_from_member_struct(C(member_idx));
            end
            if ~isempty(bestfits_transect), return, end
        end
    end

    direct_fields = {'bestfits_transect', 'transect_bestfits', 'bestfit_transect', ...
        'transect_results', 'transect'};
    for ff = 1:numel(direct_fields)
        fname = direct_fields{ff};
        if isfield(raw_results, fname)
            bestfits_transect = pick_member_result(raw_results.(fname), member_idx);
            if ~isempty(bestfits_transect), return, end
        end
    end

end


function out = extract_transect_from_member_struct(member_result)

    out = [];

    if isempty(member_result)
        return
    end

    if iscell(member_result)
        if numel(member_result) == 1
            member_result = member_result{1};
        else
            return
        end
    end

    if ~isstruct(member_result)
        return
    end

    candidate_fields = {'bestfits_transect', 'transect_bestfits', 'bestfit_transect', ...
        'transect_results', 'transect', 'bestfits'};
    for ii = 1:numel(candidate_fields)
        fname = candidate_fields{ii};
        if isfield(member_result, fname)
            out = member_result.(fname);
            if ~isempty(out)
                return
            end
        end
    end

    pred_names = {'predN_10', 'predN_14', 'predN_26', ...
        'N10_pred', 'N14_pred', 'N26_pred', ...
        'chi2_all', 'logL_all', 'misfit_all'};
    for ii = 1:numel(pred_names)
        if isfield(member_result, pred_names{ii})
            out = member_result;
            return
        end
    end

end


function out = pick_member_result(container, member_idx)

    out = [];

    if isempty(container)
        return
    end

    if iscell(container)
        if numel(container) >= member_idx
            out = container{member_idx};
        elseif numel(container) == 1
            out = container{1};
        end
        return
    end

    if isstruct(container)
        if numel(container) >= member_idx
            out = container(member_idx);
        elseif numel(container) == 1
            out = container;
        end
        return
    end

    out = [];

end


function stats = transect_prediction_log_likelihood(data, bestfits)

    [has_model_stats, stats] = extract_model_fit_statistics(bestfits);
    if has_model_stats
        return
    end

    specs = transect_nuclide_specs();

    chi2 = 0;
    n_obs = 0;

    for ii = 1:numel(data)
        s = get_data_item(data, ii);

        for jj = 1:numel(specs)
            sp = specs(jj);

            if ~is_active_measurement(s, sp)
                continue
            end

            pred_val = prediction_value_for_sample(bestfits, sp, ii);
            obs_val = scalar_field_value(s, sp.N_field, NaN);
            sig_val = scalar_field_value(s, sp.dN_field, NaN);

            if ~isfinite(pred_val) || ~isfinite(obs_val) || ~isfinite(sig_val) || sig_val <= 0
                continue
            end

            r = (pred_val - obs_val) ./ sig_val;
            chi2 = chi2 + r.^2;
            n_obs = n_obs + 1;
        end
    end

    if n_obs > 0
        logL = -0.5 .* chi2;
        reduced_chi2 = chi2 ./ n_obs;
    else
        logL = NaN;
        chi2 = NaN;
        reduced_chi2 = NaN;
    end

    stats = struct();
    stats.chi2 = chi2;
    stats.n_obs = n_obs;
    stats.logL = logL;
    stats.reduced_chi2 = reduced_chi2;

end


function [ok, stats] = extract_model_fit_statistics(bestfits)

    stats = struct('chi2', NaN, 'n_obs', 0, 'logL', NaN, 'reduced_chi2', NaN);
    ok = false;

    if isempty(bestfits) || ~isstruct(bestfits)
        return
    end

    logL = first_finite_scalar_field(bestfits, { ...
        'logL_all', 'log_likelihood', 'logL_101426', ...
        'logL_1014', 'logL_1026', 'logL_10', 'logL_14', 'logL_26'});

    chi2 = first_finite_scalar_field(bestfits, { ...
        'chi2_all', 'chi2', 'chi2_101426', ...
        'chi2_1014', 'chi2_1026', 'chi2_10', 'chi2_14', 'chi2_26'});

    n_obs = first_finite_scalar_field(bestfits, { ...
        'nobs_all', 'n_observations', 'nobs_101426', ...
        'nobs_1014', 'nobs_1026', 'nobs_10', 'nobs_14', 'nobs_26'});

    rchi2 = first_finite_scalar_field(bestfits, { ...
        'rchi2_all', 'reduced_chi2', 'rchi2_101426', ...
        'rchi2_1014', 'rchi2_1026', 'rchi2_10', 'rchi2_14', 'rchi2_26'});

    misfit = first_finite_scalar_field(bestfits, { ...
        'misfit_all', 'misfit_101426', 'misfit_1014', ...
        'misfit_1026', 'misfit_10', 'misfit_14', 'misfit_26'});

    if isfinite(logL)
        ok = true;
        stats.logL = logL;
        if isfinite(chi2)
            stats.chi2 = chi2;
        else
            stats.chi2 = max(0, -2 .* logL);
        end

    elseif isfinite(chi2)
        ok = true;
        stats.chi2 = chi2;
        stats.logL = -0.5 .* chi2;

    elseif isfinite(misfit)
        ok = true;
        stats.chi2 = misfit;
        stats.logL = -0.5 .* misfit;
    end

    if ok
        if isfinite(n_obs) && n_obs > 0
            stats.n_obs = n_obs;
        else
            stats.n_obs = 1;
        end

        if isfinite(rchi2)
            stats.reduced_chi2 = rchi2;
        elseif isfinite(stats.chi2) && stats.n_obs > 0
            stats.reduced_chi2 = stats.chi2 ./ stats.n_obs;
        end
    end

end


function value = first_finite_scalar_field(S, candidate_fields)

    value = NaN;

    if isempty(S) || ~isstruct(S)
        return
    end

    for ii = 1:numel(candidate_fields)
        field_name = candidate_fields{ii};
        if ~isfield(S, field_name)
            continue
        end

        try
            raw = [S.(field_name)];
        catch
            try
                raw = S(1).(field_name);
            catch
                continue
            end
        end

        vals = numeric_values_local(raw);
        vals = vals(isfinite(vals));
        if ~isempty(vals)
            value = vals(1);
            return
        end
    end

end


function print_raw_ensemble_diagnostic(raw_results, bestfits_transect)

    fprintf('  Diagnostic: raw imported-ensemble output fields:\n');
    if isstruct(raw_results)
        f = fieldnames(raw_results);
        n_show = min(30, numel(f));
        for ii = 1:n_show
            fprintf('    %s\n', f{ii});
        end
        if numel(f) > n_show
            fprintf('    ... %d additional fields not printed\n', numel(f) - n_show);
        end
    else
        fprintf('    raw_results is not a struct.\n');
    end

    fprintf('  Diagnostic: extracted transect bestfit fields:\n');
    if isstruct(bestfits_transect)
        f = fieldnames(bestfits_transect);
        n_show = min(30, numel(f));
        for ii = 1:n_show
            fprintf('    %s\n', f{ii});
        end
        if numel(f) > n_show
            fprintf('    ... %d additional fields not printed\n', numel(f) - n_show);
        end
    else
        fprintf('    extracted transect bestfit is empty or not a struct.\n');
    end

end


function fig = plot_figure08(figure_data, run_options)

    t = figure_data.ensemble.time_grid_ka(:);
    Z = figure_data.ensemble.history_matrix_m;
    W = figure_data.weights.member_weight(:);

    n_members = size(Z, 2);
    n_top = min(run_options.n_top_histories, n_members);
    top_members = figure_data.weights.rank_member_index(1:n_top);

    fig = figure('Color', 'w', 'Units', 'centimeters', ...
        'Position', [2 2 18.5 15.2]);

    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    axA = nexttile(tl, 1, [1 2]);
    hold(axA, 'on');

    envelope_colour = [0.76 0.86 0.95];
    median_colour = [0.00 0.24 0.52];

    n_plot = min(run_options.max_spaghetti_lines, n_members);
    h_all = gobjects(1, 1);
    for ii = 1:n_plot
        if ii == 1
            h_all = plot(axA, t, Z(:, ii), '-', ...
                'Color', [0.78 0.78 0.78], 'LineWidth', 0.6);
        else
            plot(axA, t, Z(:, ii), '-', ...
                'Color', [0.78 0.78 0.78], 'LineWidth', 0.6);
        end
    end

    q05 = figure_data.summary.q05(:);
    q95 = figure_data.summary.q95(:);
    interval_width = q95 - q05;

    finite_Z = Z(isfinite(Z));
    if isempty(finite_Z)
        z_span_for_interval = 1;
    else
        z_span_for_interval = max(finite_Z) - min(finite_Z);
        if z_span_for_interval <= 0
            z_span_for_interval = 1;
        end
    end

    visible_interval = any(isfinite(interval_width) & ...
        interval_width > max(1.0, 0.001 .* z_span_for_interval));
    h_env = gobjects(0, 1);

    if visible_interval
        h_env = fill(axA, [t; flipud(t)], [q05; flipud(q95)], ...
            envelope_colour, 'EdgeColor', 'none', 'FaceAlpha', 0.55);
    end

    top_colours = green_shades(n_top);

    h_top = gobjects(n_top, 1);
    for kk = n_top:-1:1
        idx = top_members(kk);
        colour_idx = min(kk, size(top_colours, 1));
        h_top(kk) = plot(axA, t, Z(:, idx), '-', ...
            'Color', top_colours(colour_idx, :), ...
            'LineWidth', 1.4);
    end

    h_med = plot(axA, t, figure_data.summary.q50(:), '-', ...
        'Color', median_colour, 'LineWidth', 2.2);

    xlim(axA, [0 max(t)]);
    y_limits_A = padded_limits(Z(:), 0.06);
    y_span_A = max(diff(y_limits_A), 1);
    y_limits_A(2) = y_limits_A(2) + 0.24 .* y_span_A;
    ylim(axA, y_limits_A);

    xlabel(axA, 'Time (ka)');
    ylabel(axA, 'Ice-surface elevation (m)');
    grid(axA, 'on');
    box(axA, 'on');

    set(axA, 'XDir', 'normal');

    n_legend_top = min(3, n_top);
    if visible_interval
        legend_items = [h_env; h_all; h_med; h_top(1:n_legend_top)];
        legend_labels = [{'Weighted 5-95% interval'}, {'All imported histories'}, {'Weighted median'}, ...
            arrayfun(@(x) sprintf('Rank %d: member %d', x, top_members(x)), ...
            1:n_legend_top, 'UniformOutput', false)];
    else
        legend_items = [h_all; h_med; h_top(1:n_legend_top)];
        legend_labels = [{'All imported histories'}, {'Weighted median'}, ...
            arrayfun(@(x) sprintf('Rank %d: member %d', x, top_members(x)), ...
            1:n_legend_top, 'UniformOutput', false)];
    end

    h_leg = legend(axA, legend_items, legend_labels, 'Location', 'northeast', ...
        'Box', 'off');
    try
        h_leg.NumColumns = 2;
    catch
    end

    axB = nexttile(tl, 3);
    hold(axB, 'on');

    ranks = (1:n_members)';
    ranked_rel_logL = figure_data.weights.ranked_relative_logL(:);

    logL_colour = [0.10 0.62 0.34];

    plot(axB, ranks, ranked_rel_logL, '.-', ...
        'Color', logL_colour, 'LineWidth', 1.35, ...
        'MarkerSize', 13, 'MarkerFaceColor', logL_colour);
    ylabel(axB, 'Relative log likelihood (\Delta log L)');

    finite_rel = ranked_rel_logL(isfinite(ranked_rel_logL));
    if isempty(finite_rel)
        ylim(axB, [-1 0]);
    else
        lower_lim = min(finite_rel);
        if lower_lim == 0
            lower_lim = -1;
        end
        ylim(axB, [lower_lim .* 1.05 0]);
    end

    xlabel(axB, 'Ensemble member, ranked by likelihood');
    xlim(axB, [0.5 n_members + 0.5]);

    tick_labels = arrayfun(@(x) sprintf('%d', x), ...
        figure_data.weights.rank_member_index(:), 'UniformOutput', false);
    set(axB, 'XTick', 1:n_members, 'XTickLabel', tick_labels);
    try
        axB.YAxis.Color = [0 0 0];
        axB.XAxis.Color = [0 0 0];
    catch
        set(axB, 'YColor', [0 0 0], 'XColor', [0 0 0]);
    end
    grid(axB, 'on');
    box(axB, 'on');

    axC = nexttile(tl, 4);
    plot_transect_fit_panel(axC, figure_data.transect_fit);

end


function fit_data = build_transect_fit_data( ...
    transect_data, inputsMC, imported_ice_surface, ranked_members, member_weight, ...
    ensemble_results, model_interval, run_options)

    fit_data = struct();
    fit_data.records = struct([]);
    fit_data.x_label = 'Sample position/elevation';
    fit_data.rank_member_index = ranked_members(:);

    if isempty(transect_data)
        return
    end

    n_top = min(run_options.n_top_histories, numel(ranked_members));
    if n_top < 1
        return
    end

    try
        transect_forward_data = prepare_model_data_for_forward(transect_data, inputsMC.nuclides);
    catch
        try
            transect_forward_data = prepare_model_data_for_forward(transect_data);
        catch
            transect_forward_data = transect_data;
        end
    end

    n_members = count_imported_members(imported_ice_surface);
    all_predictions = cell(n_members, 1);

    if isfield(ensemble_results, 'member_results') && ...
            iscell(ensemble_results.member_results) && ...
            numel(ensemble_results.member_results) >= n_members
        all_predictions = ensemble_results.member_results(:);
    else
        for ii = 1:n_members
            inputs_top = inputsMC;
            inputs_top.imported_ice_surface = subset_imported_ensemble(imported_ice_surface, ii);
            inputs_top.suppress_progress = true;

            try
                all_predictions{ii} = icesurface_transect( ...
                    transect_forward_data, inputs_top, model_interval, 1, []);
            catch ME
                fprintf('  Could not calculate transect prediction for imported member %d: %s\n', ...
                    ii, ME.message);
                all_predictions{ii} = [];
            end
        end
    end

    top_predictions = cell(n_top, 1);
    for rr = 1:n_top
        idx = ranked_members(rr);
        if idx >= 1 && idx <= numel(all_predictions)
            top_predictions{rr} = all_predictions{idx};
        end
    end

    [fit_data.records, fit_data.x_label] = collect_transect_fit_records( ...
        transect_forward_data, top_predictions, all_predictions, member_weight, ...
        ranked_members(1:n_top));

end


function Esub = subset_imported_ensemble(imported_ice_surface, member_idx)

    E = unwrap_imported_ensemble(imported_ice_surface);

    if isnumeric(E)
        if size(E, 2) >= member_idx + 1
            Esub = E(:, [1 member_idx + 1]);
        elseif size(E, 2) == 2
            Esub = E;
        else
            error('Cannot subset numeric imported ensemble for member %d.', member_idx);
        end
        return
    end

    if istable(E)
        if width(E) >= member_idx + 1
            Esub = E(:, [1 member_idx + 1]);
        elseif width(E) == 2
            Esub = E;
        else
            error('Cannot subset table imported ensemble for member %d.', member_idx);
        end
        return
    end

    if iscell(E)
        Esub = E(member_idx);
        return
    end

    if isstruct(E)
        if numel(E) > 1
            Esub = E(member_idx);
            return
        end

        if isfield(E, 'data') && isnumeric(E.data) && size(E.data, 2) >= member_idx + 1
            Esub = E;
            Esub.data = E.data(:, [1 member_idx + 1]);
            return
        end

        Esub = E;
        return
    end

    error('Unsupported imported ensemble type for subsetting.');

end


function [records, x_label] = collect_transect_fit_records( ...
    data, top_predictions, all_predictions, member_weight, top_members)

    specs = transect_nuclide_specs();
    n_top = numel(top_predictions);

    records = struct('sample_index', {}, 'x', {}, 'sample_name', {}, ...
        'nuclide', {}, 'N', {}, 'dN', {}, ...
        'pred_rank1', {}, 'pred_rank2', {}, 'pred_rank3', {}, ...
        'pred_weighted', {});

    x_label = 'Sample position/elevation';

    n_samples = numel(data);
    for ii = 1:n_samples
        s = get_data_item(data, ii);
        [x, this_x_label] = infer_transect_sample_x(s, ii);
        if isempty(x_label) || strcmp(x_label, 'Sample position/elevation')
            x_label = this_x_label;
        end

        sample_name = get_sample_name_local(s, ii);

        for jj = 1:numel(specs)
            sp = specs(jj);
            if ~is_active_measurement(s, sp)
                continue
            end

            rec = struct();
            rec.sample_index = ii;
            rec.x = x;
            rec.sample_name = sample_name;
            rec.nuclide = sp.label;
            rec.N = scalar_field_value(s, sp.N_field, NaN);
            rec.dN = scalar_field_value(s, sp.dN_field, NaN);
            rec.pred_rank1 = NaN;
            rec.pred_rank2 = NaN;
            rec.pred_rank3 = NaN;
            rec.pred_weighted = NaN;

            for rr = 1:min(3, n_top)
                pred_val = prediction_value_for_sample(top_predictions{rr}, sp, ii);
                rec.(sprintf('pred_rank%d', rr)) = pred_val;
            end

            if nargin >= 4 && ~isempty(all_predictions) && ~isempty(member_weight)
                pred_all = nan(numel(all_predictions), 1);
                for kk = 1:numel(all_predictions)
                    pred_all(kk) = prediction_value_for_sample(all_predictions{kk}, sp, ii);
                end
                valid = isfinite(pred_all) & pred_all > 0 & isfinite(member_weight(:));
                if any(valid)
                    rec.pred_weighted = weighted_quantile_1d(pred_all(valid), member_weight(valid), 0.50);
                end
            end

            records(end+1) = rec;
        end
    end

    if isempty(records)
        fprintf('  Transect-fit panel diagnostic: no active measured transect records found.\n');
        return
    end

    n_pred = 0;
    for ii = 1:numel(records)
        n_pred = n_pred + sum(isfinite([records(ii).pred_rank1, records(ii).pred_rank2, ...
            records(ii).pred_rank3, records(ii).pred_weighted]));
    end
    if n_pred == 0
        fprintf(['  Transect-fit panel diagnostic: measured transect data were found, ', ...
            'but no imported-member prediction values could be parsed.\n']);
    end

end


function plot_transect_fit_panel(ax, fit_data)

    cla(ax);
    hold(ax, 'on');

    if ~isfield(fit_data, 'records') || isempty(fit_data.records)
        text(ax, 0.5, 0.5, 'Transect-fit data unavailable', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
        axis(ax, 'off');
        return
    end

    specs = transect_nuclide_specs();
    records = fit_data.records;

    legend_items = gobjects(0, 1);
    legend_labels = {};

    rank_styles = {'-', '--', ':'};

    for jj = 1:numel(specs)
        sp = specs(jj);
        mask = strcmp({records.nuclide}, sp.label);
        if ~any(mask)
            continue
        end

        rr = records(mask);
        y = [rr.x]';
        N = [rr.N]';
        dN = [rr.dN]';
        P1 = [rr.pred_rank1]';
        P2 = [rr.pred_rank2]';
        P3 = [rr.pred_rank3]';
        Pw = [rr.pred_weighted]';

        valid_obs = isfinite(y) & isfinite(N) & N > 0 & isfinite(dN) & dN >= 0;
        pred_matrix = [P1, P2, P3];
        valid_any_pred = any(isfinite(pred_matrix) & pred_matrix > 0, 2);
        valid_weighted = isfinite(y) & isfinite(Pw) & Pw > 0;

        if ~any(valid_obs) && ~any(valid_any_pred) && ~any(valid_weighted)
            continue
        end

        [~, order] = sort(y);

        if any(valid_obs)
            obs_order = order(valid_obs(order));
            for kk = obs_order(:)'
                xerr = max(dN(kk), 0);
                line(ax, [N(kk) - xerr, N(kk) + xerr], [y(kk), y(kk)], ...
                    'Color', sp.colour, 'LineWidth', 0.9);
            end
            h_obs = plot(ax, N(obs_order), y(obs_order), 'o', ...
                'Color', sp.colour, 'MarkerFaceColor', 'w', ...
                'MarkerEdgeColor', sp.colour, 'LineStyle', 'none', ...
                'LineWidth', 1.0, 'MarkerSize', 4.8);
            legend_items(end+1, 1) = h_obs;
            legend_labels{end+1} = [sp.label ' measured'];
        end

        for rk = 1:3
            P = pred_matrix(:, rk);
            valid_pred = isfinite(y) & isfinite(P) & P > 0;
            if ~any(valid_pred)
                continue
            end

            pred_order = order(valid_pred(order));
            if rk == 1
                lw = 1.7;
                marker_size = 4.8;
                face_colour = sp.colour;
            else
                lw = 1.0;
                marker_size = 3.6;
                face_colour = 'none';
            end

            h_pred = plot(ax, P(pred_order), y(pred_order), rank_styles{rk}, ...
                'Color', sp.colour, 'LineWidth', lw, ...
                'Marker', 's', 'MarkerSize', marker_size, ...
                'MarkerFaceColor', face_colour, ...
                'MarkerEdgeColor', sp.colour);

            if rk == 1
                legend_items(end+1, 1) = h_pred;
                legend_labels{end+1} = [sp.label ' rank 1'];
            end
        end

        if any(valid_weighted)
            weighted_order = order(valid_weighted(order));
            h_weighted = plot(ax, Pw(weighted_order), y(weighted_order), 'd', ...
                'Color', sp.colour, 'MarkerFaceColor', sp.colour, ...
                'MarkerEdgeColor', [0 0 0], 'LineStyle', 'none', ...
                'LineWidth', 0.7, 'MarkerSize', 5.4);
            legend_items(end+1, 1) = h_weighted;
            legend_labels{end+1} = [sp.label ' weighted'];
        end
    end

    xlabel(ax, 'Transect concentration (atoms g^{-1})');
    ylabel(ax, fit_data.x_label);
    grid(ax, 'on');
    box(ax, 'on');

    all_values = [];
    for ii = 1:numel(records)
        all_values = [all_values; records(ii).N; records(ii).pred_rank1; ...
            records(ii).pred_rank2; records(ii).pred_rank3; records(ii).pred_weighted];
    end
    positive_values = all_values(isfinite(all_values) & all_values > 0);
    if ~isempty(positive_values)
        set(ax, 'XScale', 'log');
    end

    if ~isempty(legend_items)
        legend(ax, legend_items, legend_labels, ...
            'Location', 'best', 'Box', 'off', 'FontSize', 7.5);
    end

end


function specs = transect_nuclide_specs()

    specs = struct( ...
        'label', {'^{10}Be', '^{14}C', '^{26}Al'}, ...
        'flag_field', {'nuclide10', 'nuclide14', 'nuclide26'}, ...
        'N_field', {'N10', 'N14', 'N26'}, ...
        'dN_field', {'dN10', 'dN14', 'dN26'}, ...
        'pred_field', {'predN_10', 'predN_14', 'predN_26'}, ...
        'colour', {[0.208 0.475 0.694], [0.860 0.098 0.106], [0.962 0.479 0.000]});

end


function tf = is_active_measurement(s, sp)

    flag_ok = true;
    if isfield(s, sp.flag_field)
        flag_ok = scalar_field_value(s, sp.flag_field, 0) == 1;
    end

    N = scalar_field_value(s, sp.N_field, NaN);
    dN = scalar_field_value(s, sp.dN_field, NaN);

    tf = flag_ok && isfinite(N) && N > 0 && isfinite(dN) && dN >= 0;

end


function val = prediction_value_for_sample(bestfits, sp, idx)

    val = NaN;
    if isempty(bestfits) || ~isstruct(bestfits)
        return
    end

    candidate_fields = prediction_field_candidates(sp);

    for ff = 1:numel(candidate_fields)
        field_name = candidate_fields{ff};
        if ~isfield(bestfits, field_name)
            continue
        end

        try
            raw = [bestfits.(field_name)];
        catch
            try
                raw = bestfits(1).(field_name);
            catch
                continue
            end
        end

        values = numeric_values_local(raw);
        if isempty(values)
            continue
        end

        if isvector(values)
            vec = values(:)';
        else
            if size(values, 1) == 1
                vec = values(1, :);
            elseif size(values, 2) == 1
                vec = values(:)';
            else
                vec = values(1, :);
            end
        end

        if numel(vec) >= idx && isfinite(vec(idx))
            val = vec(idx);
            return
        end
    end

    nested_fields = {'predictions', 'prediction', 'model_predictions', 'outputs'};
    for nn = 1:numel(nested_fields)
        nf = nested_fields{nn};
        if isfield(bestfits, nf) && isstruct(bestfits(1).(nf))
            val = prediction_value_for_sample(bestfits(1).(nf), sp, idx);
            if isfinite(val)
                return
            end
        end
    end

end


function fields = prediction_field_candidates(sp)

    switch char(sp.N_field)
        case 'N10'
            fields = {'predN_10', 'predN10', 'N10_pred', 'pred_10', ...
                'prediction_10', 'modelN10', 'N10_model', 'N10'};
        case 'N14'
            fields = {'predN_14', 'predN14', 'N14_pred', 'pred_14', ...
                'prediction_14', 'modelN14', 'N14_model', 'N14'};
        case 'N26'
            fields = {'predN_26', 'predN26', 'N26_pred', 'pred_26', ...
                'prediction_26', 'modelN26', 'N26_model', 'N26'};
        otherwise
            fields = {sp.pred_field};
    end

    fields = [{sp.pred_field}, fields];
    [~, ia] = unique(fields, 'stable');
    fields = fields(ia);

end


function values = numeric_values_local(raw)

    values = [];

    if isempty(raw)
        return
    end

    if isnumeric(raw) || islogical(raw)
        values = double(raw);
        return
    end

    if iscell(raw)
        tmp = [];
        for ii = 1:numel(raw)
            vi = numeric_values_local(raw{ii});
            if ~isempty(vi)
                tmp = [tmp; vi(:)];
            end
        end
        values = tmp;
        return
    end

    if istable(raw)
        try
            values = table2array(raw);
            values = double(values);
        catch
            values = [];
        end
        return
    end

end


function [x, x_label] = infer_transect_sample_x(s, idx)

    elevation_fields = {'sample_elevation_m', 'elevation_m', 'elevation', ...
        'elev_m', 'elev', 'altitude_m', 'altitude', 'z_m', 'z'};
    position_fields = {'sample_position_m', 'position_m', 'position', ...
        'distance_m', 'distance', 'height_m', 'height'};

    for ii = 1:numel(elevation_fields)
        if isfield(s, elevation_fields{ii})
            x = scalar_field_value(s, elevation_fields{ii}, NaN);
            if isfinite(x)
                x_label = 'Sample elevation (m)';
                return
            end
        end
    end

    for ii = 1:numel(position_fields)
        if isfield(s, position_fields{ii})
            x = scalar_field_value(s, position_fields{ii}, NaN);
            if isfinite(x)
                x_label = 'Sample position (m)';
                return
            end
        end
    end

    x = idx;
    x_label = 'Sample number';

end


function s = get_data_item(data, idx)

    if iscell(data)
        s = data{idx};
    else
        s = data(idx);
    end

end


function value = scalar_field_value(s, field_name, fallback)

    value = fallback;
    if ~isfield(s, field_name)
        return
    end

    tmp = s.(field_name);
    if isnumeric(tmp) || islogical(tmp)
        tmp = double(tmp(:));
        if ~isempty(tmp)
            value = tmp(1);
        end
    end

end


function name = get_sample_name_local(s, idx)

    name_fields = {'name', 'sample_name', 'sample', 'SampleID', 'id'};
    for ii = 1:numel(name_fields)
        if isfield(s, name_fields{ii})
            tmp = s.(name_fields{ii});
            if ischar(tmp) || isstring(tmp)
                name = char(tmp);
                return
            end
        end
    end

    name = sprintf('sample_%d', idx);

end



function require_measured_dataset(input_stem)

    data_file = [input_stem '.xlsx'];
    if exist(data_file, 'file') ~= 2
        error(['Could not find measured dataset: ', data_file, newline, ...
            'Expected the example measured-data spreadsheets to be in ', ...
            'Model_v0.4/Measured_datasets/.']);
    end

end

function imported_history_file = find_imported_history_file()

    script_dir = fileparts(mfilename('fullpath'));
    if isempty(script_dir)
        script_dir = pwd;
    end

    candidates = { ...
        fullfile(script_dir, 'IceSurface_datasets', 'exampleIceSurfaceEnsemble.mat'), ...
        fullfile(script_dir, 'exampleIceSurfaceEnsemble.mat'), ...
        fullfile(pwd, 'IceSurface_datasets', 'exampleIceSurfaceEnsemble.mat'), ...
        fullfile(pwd, 'exampleIceSurfaceEnsemble.mat')};

    imported_history_file = '';
    for ii = 1:numel(candidates)
        if exist(candidates{ii}, 'file') == 2
            imported_history_file = candidates{ii};
            return
        end
    end

    error(['Could not find exampleIceSurfaceEnsemble.mat. ', ...
        'Place it in IceSurface_datasets/ or in the model-suite root folder.']);

end


function n_members = count_imported_members(imported_ice_surface)

    E = unwrap_imported_ensemble(imported_ice_surface);

    if isnumeric(E)
        if size(E, 2) >= 3
            n_members = size(E, 2) - 1;
        else
            n_members = 1;
        end
    elseif istable(E)
        n_members = max(1, width(E) - 1);
    else
        n_members = numel(E);
    end

end


function [time_grid_ka, Z, member_names] = make_history_matrix(imported_ice_surface)

    E = unwrap_imported_ensemble(imported_ice_surface);

    if isnumeric(E)
        [time_grid_ka, Z] = parse_history_matrix(E);
        member_names = default_member_names(size(Z, 2));
        return
    end

    if istable(E)
        [time_grid_ka, Z] = parse_history_table(E);
        member_names = E.Properties.VariableNames(2:end)';
        return
    end

    if isstruct(E) && numel(E) == 1
        if isfield(E, 'data') && isnumeric(E.data) && size(E.data, 2) > 2
            [time_grid_ka, Z] = parse_history_matrix(E.data);
            member_names = default_member_names(size(Z, 2));
            return
        end
    end

    n_members = numel(E);

    [time0_ka, z0_m] = extract_imported_member_history(get_collection_member(E, 1), 1);
    time_grid_ka = time0_ka(:);
    Z = nan(numel(time_grid_ka), n_members);
    Z(:, 1) = z0_m(:);

    member_names = cell(n_members, 1);
    member_names{1} = get_member_name(get_collection_member(E, 1), 1);

    for ii = 2:n_members
        [ti_ka, zi_m] = extract_imported_member_history(get_collection_member(E, ii), ii);
        if numel(ti_ka) == numel(time_grid_ka) && max(abs(ti_ka(:) - time_grid_ka(:))) < 1e-9
            Z(:, ii) = zi_m(:);
        else
            Z(:, ii) = interp1(ti_ka(:), zi_m(:), time_grid_ka(:), 'linear', 'extrap');
        end
        member_names{ii} = get_member_name(get_collection_member(E, ii), ii);
    end

end


function E = unwrap_imported_ensemble(E)

    changed = true;
    while changed
        changed = false;

        if iscell(E) && numel(E) == 1
            E = E{1};
            changed = true;
        elseif isstruct(E) && numel(E) == 1 && ~looks_like_history_member(E)
            if isfield(E, 'imported_ice_surface')
                E = E.imported_ice_surface;
                changed = true;
            elseif isfield(E, 'ice_surface_history')
                E = E.ice_surface_history;
                changed = true;
            elseif isfield(E, 'histories')
                E = E.histories;
                changed = true;
            elseif isfield(E, 'members')
                E = E.members;
                changed = true;
            elseif isfield(E, 'ensemble')
                E = E.ensemble;
                changed = true;
            end
        end
    end

end


function tf = looks_like_history_member(S)

    tf = false;
    if ~isstruct(S)
        return
    end

    time_fields = {'time_yr','time','age_yr','age','t','year_BP','time_bp_yr','time_bp'};
    z_fields = {'ice_surface_m','ice_surface','ice_surface_elevation_m', ...
        'surface_m','elevation_m','z_m','z','Z'};

    for ii = 1:numel(time_fields)
        if isfield(S, time_fields{ii})
            for jj = 1:numel(z_fields)
                if isfield(S, z_fields{jj})
                    tf = true;
                    return
                end
            end
        end
    end

    if isfield(S, 'data') || isfield(S, 'history') || isfield(S, 'values')
        tf = true;
    end

end


function member = get_collection_member(E, idx)

    if iscell(E)
        member = E{idx};
    elseif isstruct(E)
        member = E(idx);
    else
        error('Imported ensemble must be a struct array, cell array, table, or numeric matrix.');
    end

end


function [time_ka, ice_surface_m] = extract_imported_member_history(member, idx)

    if nargin < 2
        idx = NaN;
    end

    member = unwrap_imported_ensemble(member);

    if iscell(member) && numel(member) == 1
        member = member{1};
    end

    if isnumeric(member)
        [time_ka, Z] = parse_history_matrix(member);
        ice_surface_m = Z(:, 1);
        return
    end

    if istable(member)
        [time_ka, Z] = parse_history_table(member);
        ice_surface_m = Z(:, 1);
        return
    end

    if ~isstruct(member)
        error('Imported ice-surface member %g is not a supported type.', idx);
    end

    matrix_fields = {'data', 'history', 'values'};
    for ii = 1:numel(matrix_fields)
        fname = matrix_fields{ii};
        if isfield(member, fname) && isnumeric(member.(fname))
            M = double(member.(fname));
            if numel(M) > 0
                [time_ka, Z] = parse_history_matrix(M);
                ice_surface_m = Z(:, 1);
                return
            end
        end
    end

    time_fields = {'time_yr','time','age_yr','age','t','year_BP','time_bp_yr','time_bp'};
    z_fields = {'ice_surface_m','ice_surface','ice_surface_elevation_m', ...
        'surface_m','elevation_m','z_m','z','Z'};

    time_raw = [];
    for ii = 1:numel(time_fields)
        fname = time_fields{ii};
        if isfield(member, fname)
            tmp_time = member.(fname);
            time_raw = double(tmp_time(:));
            break
        end
    end

    z_raw = [];
    for ii = 1:numel(z_fields)
        fname = z_fields{ii};
        if isfield(member, fname)
            tmp_z = member.(fname);
            z_raw = double(tmp_z(:));
            break
        end
    end

    if ~isempty(time_raw) && ~isempty(z_raw)
        time_ka = convert_time_to_ka(time_raw);
        ice_surface_m = z_raw(:);
        [time_ka, ice_surface_m] = clean_history_vectors(time_ka, ice_surface_m);
        return
    end

end


function [time_ka, Z] = parse_history_matrix(M)

    M = double(M);

    if isempty(M) || ndims(M) > 2
        error('Imported ice-surface history matrix must be two-dimensional and non-empty.');
    end

    if size(M, 1) == 2 && size(M, 2) > 2
        time_raw = M(1, :)';
        Z = M(2, :)';
    elseif size(M, 2) >= 2 && size(M, 1) >= 2
        time_raw = M(:, 1);
        Z = M(:, 2:end);
    elseif size(M, 1) > 2 && size(M, 2) == 2
        time_raw = M(:, 1);
        Z = M(:, 2);
    else
        error('Imported history matrix must contain time and at least one ice-surface column.');
    end

    time_ka = convert_time_to_ka(time_raw);
    [time_ka, Z] = clean_history_matrix(time_ka, Z);

end


function [time_ka, Z] = parse_history_table(T)

    if width(T) < 2
        error('Imported history table must contain one time column and at least one ice-surface column.');
    end

    time_raw = double(T{:, 1});
    Z = double(T{:, 2:end});
    time_ka = convert_time_to_ka(time_raw);
    [time_ka, Z] = clean_history_matrix(time_ka, Z);

end


function time_ka = convert_time_to_ka(time_raw)

    time_raw = double(time_raw(:));

    finite_time = time_raw(isfinite(time_raw));
    if isempty(finite_time)
        error('Imported history time vector contains no finite values.');
    end

    if max(abs(finite_time)) > 500
        time_ka = time_raw ./ 1000;
    else
        time_ka = time_raw;
    end

end


function [time_ka, z] = clean_history_vectors(time_ka, z)

    valid = isfinite(time_ka) & isfinite(z);
    time_ka = time_ka(valid);
    z = z(valid);

    [time_ka, order] = sort(time_ka(:));
    z = z(order);

end


function [time_ka, Z] = clean_history_matrix(time_ka, Z)

    valid = isfinite(time_ka) & all(isfinite(Z), 2);
    time_ka = time_ka(valid);
    Z = Z(valid, :);

    [time_ka, order] = sort(time_ka(:));
    Z = Z(order, :);

end


function names = default_member_names(n_members)

    names = cell(n_members, 1);
    for ii = 1:n_members
        names{ii} = sprintf('member_%d', ii);
    end

end


function name = get_member_name(member, idx)

    member = unwrap_imported_ensemble(member);

    if iscell(member) && numel(member) == 1
        member = member{1};
    end

    if isstruct(member)
        if isfield(member, 'short_name')
            name = char(member.short_name);
            return
        elseif isfield(member, 'name')
            name = char(member.name);
            return
        elseif isfield(member, 'member_index')
            name = sprintf('member_%d', double(member.member_index));
            return
        end
    end

    name = sprintf('member_%d', idx);

end


function weights = extract_weights_from_ensemble_results(ensemble_results, n_members)

    if ~isfield(ensemble_results, 'ranked_table')
        error('ensemble_results.ranked_table was not found. Cannot extract imported-ensemble weights.');
    end

    T = ensemble_results.ranked_table;

    member_index = double(table_column(T, 'member_index'));
    model_posterior_weight = double(table_column(T, 'posterior_weight'));

    if any(strcmp(T.Properties.VariableNames, 'logL_all'))
        logL_all = double(table_column(T, 'logL_all'));
    elseif any(strcmp(T.Properties.VariableNames, 'log_likelihood'))
        logL_all = double(table_column(T, 'log_likelihood'));
    else
        logL_all = nan(size(model_posterior_weight));
    end

    model_member_weight = zeros(n_members, 1);
    member_logL = nan(n_members, 1);

    for ii = 1:numel(member_index)
        idx = member_index(ii);
        if isfinite(idx) && idx >= 1 && idx <= n_members
            model_member_weight(idx) = model_posterior_weight(ii);
            member_logL(idx) = logL_all(ii);
        end
    end

    if sum(model_member_weight) > 0
        model_member_weight = model_member_weight ./ sum(model_member_weight);
    end

    finite_logL = isfinite(member_logL);

    if any(finite_logL)

        rel_logL = nan(n_members, 1);
        rel_logL(finite_logL) = member_logL(finite_logL) - max(member_logL(finite_logL));

        stable_weight = zeros(n_members, 1);
        stable_weight(finite_logL) = exp(rel_logL(finite_logL));

        if sum(stable_weight) > 0
            stable_weight = stable_weight ./ sum(stable_weight);
        else
            stable_weight = ones(n_members, 1) ./ n_members;
        end

        member_weight = stable_weight;
        weight_label = 'Stable posterior weight';

        if sum(model_member_weight) > 0
            max_abs_difference = max(abs(member_weight - model_member_weight));
            l1_difference = sum(abs(member_weight - model_member_weight));

            if max_abs_difference > 1e-6
                fprintf(['Imported-ensemble weighting diagnostic:\n', ...
                    '  Model posterior_weight differs from stable logL-derived weights.\n', ...
                    '  max(abs(delta)) = %.3g; sum(abs(delta)) = %.3g.\n', ...
                    '  Compact Figure 08 uses stable exp(logL - max(logL)) weights.\n'], ...
                    max_abs_difference, l1_difference);
            end
        end

    elseif sum(model_member_weight) > 0

        member_weight = model_member_weight;
        rel_logL = log(max(member_weight, realmin));
        rel_logL = rel_logL - max(rel_logL);
        weight_label = 'Posterior weight';

    else

        member_weight = ones(n_members, 1) ./ n_members;
        rel_logL = zeros(n_members, 1);
        weight_label = 'Equal fallback weight';

    end

    if any(finite_logL)
        sort_metric = member_logL;
        sort_metric(~isfinite(sort_metric)) = -Inf;
        [~, order2] = sort(sort_metric, 'descend');
    else
        [~, order2] = sort(member_weight, 'descend');
    end

    rank_member_index = order2(:);
    ranked_weight = member_weight(rank_member_index);
    ranked_model_posterior_weight = model_member_weight(rank_member_index);

    if any(isfinite(member_logL))
        ranked_logL = member_logL(rank_member_index);
        ranked_relative_logL = ranked_logL - max(member_logL(isfinite(member_logL)));
    else
        ranked_logL = nan(n_members, 1);
        ranked_relative_logL = rel_logL(rank_member_index);
    end

    ranked_delta_logL = -ranked_relative_logL;

    weights = struct();
    weights.member_weight = member_weight;
    weights.model_member_weight = model_member_weight;
    weights.member_logL = member_logL;
    weights.rank_member_index = rank_member_index;
    weights.ranked_weight = ranked_weight;
    weights.ranked_model_posterior_weight = ranked_model_posterior_weight;
    weights.ranked_relative_logL = ranked_relative_logL;
    weights.ranked_delta_logL = ranked_delta_logL;
    weights.effective_sample_size = 1 ./ sum(member_weight .^ 2);
    weights.weight_label = weight_label;

end

function col = table_column(T, name)

    if ~istable(T)
        error('Expected ensemble_results.ranked_table to be a Matlab table.');
    end

    if ~any(strcmp(T.Properties.VariableNames, name))
        error('ranked_table does not contain required column: %s', name);
    end

    col = T.(name);

end


function metrics = compute_imported_history_metrics(time_grid_ka, Z, lowstand_threshold_m)

    n_members = size(Z, 2);

    max_surface_m = nan(n_members, 1);
    time_of_max_ka = nan(n_members, 1);
    min_ice_surface_m = nan(n_members, 1);
    time_of_min_ka = nan(n_members, 1);
    present_surface_m = nan(n_members, 1);
    lowstand_duration_ka = nan(n_members, 1);

    for ii = 1:n_members
        z = Z(:, ii);
        [max_surface_m(ii), imax] = max(z);
        [min_ice_surface_m(ii), imin] = min(z);
        time_of_max_ka(ii) = time_grid_ka(imax);
        time_of_min_ka(ii) = time_grid_ka(imin);
        present_surface_m(ii) = interp1(time_grid_ka, z, 0, 'linear', 'extrap');

        below = z <= lowstand_threshold_m;
        lowstand_duration_ka(ii) = trapz(time_grid_ka, double(below));
    end

    metrics = struct();
    metrics.max_surface_m = max_surface_m;
    metrics.time_of_max_ka = time_of_max_ka;
    metrics.min_ice_surface_m = min_ice_surface_m;
    metrics.time_of_min_ka = time_of_min_ka;
    metrics.present_surface_m = present_surface_m;
    metrics.lowstand_threshold_m = lowstand_threshold_m;
    metrics.lowstand_duration_ka = lowstand_duration_ka;

end


function metrics = merge_model_lowstand_metrics(metrics, ensemble_results, n_members)

    if ~isfield(ensemble_results, 'ranked_table')
        return
    end

    T = ensemble_results.ranked_table;
    if ~istable(T) || ~any(strcmp(T.Properties.VariableNames, 'member_index'))
        return
    end

    idx = double(T.member_index);

    if any(strcmp(T.Properties.VariableNames, 'min_ice_surface_m'))
        model_min = nan(n_members, 1);
        values = double(T.min_ice_surface_m);
        for ii = 1:numel(idx)
            if idx(ii) >= 1 && idx(ii) <= n_members
                model_min(idx(ii)) = values(ii);
            end
        end
        use = isfinite(model_min);
        metrics.min_ice_surface_m(use) = model_min(use);
    end

    if any(strcmp(T.Properties.VariableNames, 'lowstand_duration_ka'))
        model_dur = nan(n_members, 1);
        values = double(T.lowstand_duration_ka);
        for ii = 1:numel(idx)
            if idx(ii) >= 1 && idx(ii) <= n_members
                model_dur(idx(ii)) = values(ii);
            end
        end
        use = isfinite(model_dur);
        metrics.lowstand_duration_ka(use) = model_dur(use);
    end

end


function qmat = weighted_quantile_columns(X, w, prob)

    qmat = nan(size(X, 1), numel(prob));
    for ii = 1:size(X, 1)
        qmat(ii, :) = weighted_quantile_1d(X(ii, :)', w, prob);
    end

end


function colours = green_shades(n)

    if n <= 0
        colours = zeros(0, 3);
        return
    end

    anchors = [ ...
        0.00 0.36 0.16; ...
        0.00 0.50 0.23; ...
        0.10 0.62 0.34; ...
        0.35 0.73 0.47; ...
        0.62 0.83 0.61];

    if n == 1
        colours = anchors(1, :);
    else
        x_old = linspace(0, 1, size(anchors, 1));
        x_new = linspace(0, 1, n);
        colours = zeros(n, 3);
        for cc = 1:3
            colours(:, cc) = interp1(x_old, anchors(:, cc), x_new, 'linear');
        end
    end

end


function q = weighted_quantile_1d(x, w, prob)


    prob_size = size(prob);
    p = prob(:);

    x = x(:);
    w = w(:);

    ok = isfinite(x) & isfinite(w) & w >= 0;
    x = x(ok);
    w = w(ok);

    if isempty(x)
        q = nan(prob_size);
        return
    end

    if sum(w) <= 0
        w = ones(size(w));
    end

    positive = w > 0;
    x = x(positive);
    w = w(positive);

    if isempty(x)
        q = nan(prob_size);
        return
    end

    w = w ./ sum(w);

    [x, order] = sort(x);
    w = w(order);
    cw = cumsum(w);
    cw(end) = 1; % guard against floating-point round-off

    p = max(0, min(1, p));
    q_vec = nan(size(p));

    for ii = 1:numel(p)
        jj = find(cw >= p(ii), 1, 'first');
        if isempty(jj)
            jj = numel(x);
        end
        q_vec(ii) = x(jj);
    end

    q = reshape(q_vec, prob_size);

end

function lim = padded_limits(x, pad_frac)

    x = x(:);
    x = x(isfinite(x));

    if isempty(x)
        lim = [0 1];
        return
    end

    xmin = min(x);
    xmax = max(x);

    if xmin == xmax
        delta = max(abs(xmin), 1) .* 0.05;
        lim = [xmin - delta, xmax + delta];
    else
        pad = (xmax - xmin) .* pad_frac;
        lim = [xmin - pad, xmax + pad];
    end

end
