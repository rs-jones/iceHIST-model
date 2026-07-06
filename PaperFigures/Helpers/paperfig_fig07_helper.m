%% Function to set up and run model for Figure 07
% Demonstration of the iceHIST model suite.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu

function varargout = paperfig_fig07_helper(action, varargin)

switch lower(char(action))
    case 'required_functions'
        varargout{1} = { 'get_data_101426', 'get_pars', 'prepare_model_data_for_forward', 'periods_core', 'run_mcmc', 'flatten_mcmc_params', 'param_rand_gen' };
    case 'build'
        [varargout{1:nargout}] = build_figure07_data(varargin{:});
    case 'plot'
        varargout{1} = plot_figure07(varargin{:});
    otherwise
        error('Unknown helper action: %s', action);
end

end


function figure_data = build_figure07_data(data_file, run_options)

    fprintf('Building Figure 07 data with DynamicPeriods MC and MCMC engines...\n');


    scaling_model = 'LSDn';
    rock_density = 2.70;             % g cm^-3
    prod_max_depth_m = 1000;         % m
    production_rates = [];           % use model defaults
    prod_max_depth_gcm2 = prod_max_depth_m .* 100 .* rock_density;
    model_interval = 1000;           % yr

    input_name = fullfile('Measured_datasets', 'exampleCoreData_101426');
    nuclides_to_model = ["10Be", "14C"];

    sample_data_original = get_data_101426(input_name);
    sample_data_original = get_pars(sample_data_original, scaling_model, ...
        prod_max_depth_gcm2, production_rates);

    core_data_original = prepare_model_data_for_forward(sample_data_original, nuclides_to_model);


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

    truth_out = periods_core(core_data_original, truth_inputs, model_interval, 1, []);

    synthetic_options = struct();
    synthetic_options.rel_sigma_10 = 0.06;
    synthetic_options.rel_sigma_14 = 0.08;
    synthetic_options.min_sigma_10 = 1000;
    synthetic_options.min_sigma_14 = 4000;

    core_data_synthetic = apply_synthetic_measurements(core_data_original, truth_out, synthetic_options);


    n_iterations = run_options.MC_iterations;

    mc_inputs = base_periods_inputs(rock_density, truth.expo_mids_ka, truth.mids_type);
    mc_inputs.acceptance_mode = 'reduced_chi2';
    mc_inputs.reduced_chi2_threshold = 5.0;
    mc_inputs.combine_mode = 'all';

    broad_bounds = struct();
    broad_bounds.start_time_ka = [80 150];
    broad_bounds.period_duration_ka = [2 14];
    broad_bounds.subaerial_erosion_mmka = [0 40];

    mc_inputs.rand_start_t = param_rand_gen(broad_bounds.start_time_ka(1), ...
        broad_bounds.start_time_ka(2), n_iterations);
    mc_inputs.rand_expo_duration = param_rand_gen(broad_bounds.period_duration_ka(1), ...
        broad_bounds.period_duration_ka(2), n_iterations);
    mc_inputs.rand_subaerial_ero = param_rand_gen(broad_bounds.subaerial_erosion_mmka(1), ...
        broad_bounds.subaerial_erosion_mmka(2), n_iterations);
    mc_inputs.rand_subglacial_ero = zeros(1, n_iterations);

    fprintf('Running broad MC screen (%d iterations)...\n', n_iterations);
    mc_out = periods_core(core_data_synthetic, mc_inputs, model_interval, n_iterations, []);

    MC_selection = select_mc_scenarios(mc_out, n_iterations);
    fprintf('Figure 07 MC screen: %s\n', MC_selection.description);


    focused_bounds = derive_mcmc_bounds(mc_out, mc_inputs, MC_selection, broad_bounds, truth, run_options);

    mcmc_inputs = base_periods_inputs(rock_density, truth.expo_mids_ka, truth.mids_type);
    mcmc_inputs.nuclides = nuclides_to_model;
    mcmc_inputs.start_time_bnds = focused_bounds.start_time_ka;
    mcmc_inputs.expo_dur_bnds = focused_bounds.period_duration_ka;
    mcmc_inputs.subaerial_erosion_bnds = focused_bounds.subaerial_erosion_mmka;
    mcmc_inputs.acceptance_mode = 'likelihood';
    mcmc_inputs.combine_mode = 'all';

    mcmc_options = struct();
    mcmc_options.n_chains = run_options.MCMC_chains;
    mcmc_options.n_steps = run_options.MCMC_steps;
    mcmc_options.burnin = run_options.MCMC_burnin;
    mcmc_options.store_predictions = false;
    mcmc_options.proposal_fraction = 0.04;
    mcmc_options.adapt_proposal = true;
    mcmc_options.target_acceptance = [0.2 0.5];
    mcmc_options.adapt_interval = 50;
    mcmc_options.adapt_during_burnin_only = true;
    mcmc_options.adapt_scale_factor = 1.5;
    mcmc_options.enforce_duration_constraint = true;
    mcmc_options.stop_on_error = false;
    mcmc_options.max_initialisation_attempts = 500;

    fprintf('Running focused MCMC (%d chains x %d steps; burn-in %d)...\n', ...
        mcmc_options.n_chains, mcmc_options.n_steps, mcmc_options.burnin);

    MCMC_results = run_mcmc('periods', 'core', core_data_synthetic, ...
        mcmc_inputs, model_interval, mcmc_options);


    figure_data = struct();
    figure_data.truth = truth;
    figure_data.truth_out = truth_out;
    figure_data.sample_data_original = sample_data_original;
    figure_data.core_data_original = core_data_original;
    figure_data.core_data_synthetic = core_data_synthetic;
    figure_data.MC_results = mc_out;
    figure_data.MC_inputs = mc_inputs;
    figure_data.MC_selection = MC_selection;
    figure_data.broad_bounds = broad_bounds;
    figure_data.focused_bounds = focused_bounds;
    figure_data.MCMC_inputs = mcmc_inputs;
    figure_data.MCMC_options = mcmc_options;
    figure_data.MCMC_results = MCMC_results;
    figure_data.model_interval = model_interval;
    figure_data.nuclides_to_model = nuclides_to_model;
    figure_data.created = datestr(now);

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


function data_out = apply_synthetic_measurements(data_in, truth_out, synthetic_options)

    data_out = data_in;

    pred10 = get_prediction_row(truth_out, 'predN_10', numel(data_out));
    pred14 = get_prediction_row(truth_out, 'predN_14', numel(data_out));

    for ii = 1:numel(data_out)

        if isfield(data_out{ii}, 'nuclide10') && data_out{ii}.nuclide10 == 1
            if ~isfinite(pred10(ii))
                error('Synthetic 10Be prediction is not finite for model datum %d.', ii);
            end
            data_out{ii}.N10 = pred10(ii);
            data_out{ii}.dN10 = max(abs(pred10(ii)) .* synthetic_options.rel_sigma_10, ...
                synthetic_options.min_sigma_10);
        end

        if isfield(data_out{ii}, 'nuclide14') && data_out{ii}.nuclide14 == 1
            if ~isfinite(pred14(ii))
                error('Synthetic 14C prediction is not finite for model datum %d.', ii);
            end
            data_out{ii}.N14 = pred14(ii);
            data_out{ii}.dN14 = max(abs(pred14(ii)) .* synthetic_options.rel_sigma_14, ...
                synthetic_options.min_sigma_14);
        end

    end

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


function focused = derive_mcmc_bounds(mc_out, mc_inputs, selection, broad, truth, run_options)

    idx = selection.accepted_indices;

    if isempty(idx)
        idx = selection.best_idx;
    end

    start_vals = get_mc_values(mc_out, 'start_time_ka', idx);
    dur_vals = get_mc_values(mc_out, 'expo_duration_ka', idx);
    ero_vals = get_mc_values_from_inputs_or_nan(mc_inputs, 'rand_subaerial_ero', idx);

    if all(~isfinite(ero_vals))
        ero_vals = repmat(mean(broad.subaerial_erosion_mmka), size(start_vals));
    end

    focused = struct();
    focused.start_time_ka = bounds_from_values(start_vals, broad.start_time_ka, 8.0, ...
        truth.start_time_ka, run_options.ensure_truth_inside_focused_bounds);
    focused.period_duration_ka = bounds_from_values(dur_vals, broad.period_duration_ka, 1.5, ...
        truth.period_duration_ka, run_options.ensure_truth_inside_focused_bounds);
    focused.subaerial_erosion_mmka = bounds_from_values(ero_vals, broad.subaerial_erosion_mmka, 8.0, ...
        truth.subaerial_erosion_mmka, run_options.ensure_truth_inside_focused_bounds);

    fprintf('Focused MCMC bounds from MC-compatible scenarios:\n');
    fprintf('  start time: %.2f to %.2f ka\n', focused.start_time_ka);
    fprintf('  period duration: %.2f to %.2f ka\n', focused.period_duration_ka);
    fprintf('  subaerial erosion: %.2f to %.2f mm/ka\n', focused.subaerial_erosion_mmka);

end


function vals = get_mc_values(mc_out, field_name, idx)

    vals = NaN(size(idx));
    if isfield(mc_out, field_name) && ~isempty(mc_out.(field_name))
        raw = mc_out.(field_name);
        raw = raw(:)';
        good = idx >= 1 & idx <= numel(raw);
        vals(good) = raw(idx(good));
    end

end


function vals = get_mc_values_from_inputs_or_nan(mc_inputs, field_name, idx)

    vals = NaN(size(idx));
    if isfield(mc_inputs, field_name) && ~isempty(mc_inputs.(field_name))
        raw = mc_inputs.(field_name);
        raw = raw(:)';
        good = idx >= 1 & idx <= numel(raw);
        vals(good) = raw(idx(good));
    end

end


function bounds = bounds_from_values(x, broad_bounds, min_width, truth_value, ensure_truth)

    x = x(isfinite(x));

    if isempty(x)
        bounds = broad_bounds;
    else
        q = local_percentiles(x, [5 95]);
        width = q(2) - q(1);
        if ~isfinite(width) || width <= 0
            centre = mean(q, 'omitnan');
            q = [centre - min_width ./ 2, centre + min_width ./ 2];
            width = min_width;
        end

        pad = max(0.20 .* width, min_width .* 0.25);
        bounds = [q(1)-pad, q(2)+pad];
    end

    if ensure_truth && isfinite(truth_value)
        bounds(1) = min(bounds(1), truth_value - min_width ./ 2);
        bounds(2) = max(bounds(2), truth_value + min_width ./ 2);
    end

    bounds(1) = max(broad_bounds(1), bounds(1));
    bounds(2) = min(broad_bounds(2), bounds(2));

    if bounds(2) <= bounds(1)
        centre = mean(broad_bounds);
        bounds = [centre - min_width ./ 2, centre + min_width ./ 2];
        bounds(1) = max(broad_bounds(1), bounds(1));
        bounds(2) = min(broad_bounds(2), bounds(2));
    end

end


function fig = plot_figure07(figure_data, run_options)

    col = figure_colours();

    fig = figure('Name', 'Fig07_MC_to_MCMC_workflow', 'Color', 'w');
    set(fig, 'Units', 'centimeters', 'Position', [2 2 19.5 13.5]);

    t = tiledlayout(fig, 2, 3, 'Padding', 'loose', 'TileSpacing', 'compact');

    axA = nexttile(t, [1 2]);
    plot_mc_to_mcmc_panel(axA, figure_data, col);

    axB = nexttile(t, 3);
    plot_trace_panel(axB, figure_data, col);

    axC1 = nexttile(t, 4);
    plot_posterior_histogram(axC1, figure_data, 'start_time_ka', ...
        'Start time (ka)', figure_data.truth.start_time_ka, col, true);

    axC2 = nexttile(t, 5);
    plot_posterior_histogram(axC2, figure_data, 'period_duration_ka', ...
        'Period duration (kyr)', figure_data.truth.period_duration_ka, col, false);

    axC3 = nexttile(t, 6);
    plot_posterior_histogram(axC3, figure_data, 'subaerial_erosion_mmka', ...
        'Subaerial erosion (mm ka^{-1})', figure_data.truth.subaerial_erosion_mmka, col, false);

end


function plot_mc_to_mcmc_panel(ax, figure_data, col)

    axes(ax);
    cla(ax); hold(ax, 'on');

    mc = figure_data.MC_results;
    sel = figure_data.MC_selection;
    truth = figure_data.truth;
    focused = figure_data.focused_bounds;

    x_all = mc.start_time_ka(:);
    y_all = mc.expo_duration_ka(:);

    accepted = false(size(x_all));
    accepted(sel.accepted_indices) = true;

    h_all = scatter(ax, x_all(~accepted), y_all(~accepted), 10, ...
        'MarkerFaceColor', col.mc_rejected, 'MarkerEdgeColor', 'none', ...
        'MarkerFaceAlpha', 0.25);
    h_acc = scatter(ax, x_all(accepted), y_all(accepted), 18, ...
        'MarkerFaceColor', col.mc_accepted, 'MarkerEdgeColor', 'none', ...
        'MarkerFaceAlpha', 0.70);

    rectangle('Parent', ax, 'Position', [focused.start_time_ka(1), focused.period_duration_ka(1), ...
        diff(focused.start_time_ka), diff(focused.period_duration_ka)], ...
        'EdgeColor', col.mcmc, 'LineWidth', 1.6, 'LineStyle', '--');

    h_truth = plot(ax, truth.start_time_ka, truth.period_duration_ka, 'p', ...
        'MarkerSize', 10, 'MarkerFaceColor', col.truth, ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.8);

    h_box = plot(ax, NaN, NaN, '--', 'Color', col.mcmc, 'LineWidth', 1.6);

    set(ax, 'Box', 'on', 'FontSize', 8, 'Layer', 'top');
    grid(ax, 'on'); ax.GridAlpha = 0.15;

    xlabel(ax, 'Model start time (ka)');
    ylabel(ax, 'Exposure-window duration (kyr)');
    xlim(ax, figure_data.broad_bounds.start_time_ka);
    ylim(ax, figure_data.broad_bounds.period_duration_ka);

    legend(ax, [h_all h_acc h_box h_truth], ...
        {'MC rejected/low-rank', 'MC compatible', 'MCMC bounds', 'Synthetic truth'}, ...
        'Location', 'southoutside', 'Orientation', 'horizontal', ...
        'NumColumns', 4, 'Box', 'off', 'FontSize', 7);

end


function plot_trace_panel(ax, figure_data, col)

    axes(ax);
    cla(ax); hold(ax, 'on');

    R = figure_data.MCMC_results;
    opts = R.mcmc_options;
    params = R.chain.params;
    schema = R.param_schema;
    param_names = R.param_names;

    trace_params = {'start_time_ka', 'period_duration_ka', 'subaerial_erosion_mmka'};
    trace_labels = {'Start', 'Duration', 'Erosion'};
    trace_cols = [col.param1; col.param2; col.param3];

    n_steps = size(params, 1);
    n_chains = size(params, 3);

    legend_handles = gobjects(numel(trace_params), 1);

    for pp = 1:numel(trace_params)

        pidx = find(strcmp(param_names, trace_params{pp}), 1);
        if isempty(pidx)
            continue
        end

        bounds = schema(pidx).bounds;
        denom = bounds(2) - bounds(1);
        if denom <= 0
            denom = 1;
        end

        for cc = 1:n_chains
            y = (params(:, pidx, cc) - bounds(1)) ./ denom;
            y = y + (pp - 1) .* 1.15;

            line_col = lighten_colour(trace_cols(pp, :), 0.25 + 0.12 .* (cc-1));
            plot(ax, 1:n_steps, y, '-', 'Color', line_col, 'LineWidth', 0.55);
        end

        legend_handles(pp) = plot(ax, NaN, NaN, '-', ...
            'Color', trace_cols(pp, :), 'LineWidth', 1.5);
    end

    xline(ax, opts.burnin, '--', 'Burn-in', ...
        'LabelOrientation', 'horizontal', 'FontSize', 7);

    set(ax, 'Box', 'on', 'FontSize', 8, 'Layer', 'top');
    grid(ax, 'on'); ax.GridAlpha = 0.15;

    xlabel(ax, 'MCMC step');
    ylabel(ax, 'Normalised parameter trace');
    ylim(ax, [-0.15, numel(trace_params).*1.15 - 0.05]);

    yticks(ax, (0:numel(trace_params)-1).*1.15 + 0.5);
    yticklabels(ax, trace_labels);

    acc = get_acceptance_rate(R);
    valid_legend = isgraphics(legend_handles);
    lgdB = legend(ax, legend_handles(valid_legend), trace_labels(valid_legend), ...
        'Location', 'southoutside', 'Orientation', 'horizontal', ...
        'Box', 'off', 'FontSize', 6.5, 'NumColumns', 3);

    if isprop(lgdB, 'ItemTokenSize')
        lgdB.ItemTokenSize = [8 6];
    end

end


function plot_posterior_histogram(ax, figure_data, param_name, x_label, truth_value, col, show_ylabel)

    axes(ax);
    cla(ax); hold(ax, 'on');

    R = figure_data.MCMC_results;
    burnin = R.mcmc_options.burnin;
    [P, param_names] = flatten_mcmc_params(R, burnin);

    pidx = find(strcmp(param_names, param_name), 1);
    if isempty(pidx)
        text(ax, 0.5, 0.5, ['Missing parameter: ' param_name], ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
        return
    end

    x = P(:, pidx);
    x = x(isfinite(x));

    histogram(ax, x, 28, 'FaceColor', col.posterior, ...
        'EdgeColor', 'none', 'FaceAlpha', 0.75);

    med_x = local_percentiles(x, 50);

    h_truth = xline(ax, truth_value, '-', '', ...
        'Color', col.truth, 'LineWidth', 1.4);
    h_med = xline(ax, med_x, '--', '', ...
        'Color', col.mcmc, 'LineWidth', 1.2);

    set(ax, 'Box', 'on', 'FontSize', 8, 'Layer', 'top');
    grid(ax, 'on'); ax.GridAlpha = 0.15;

    xlabel(ax, x_label);
    if show_ylabel
        ylabel(ax, 'Posterior samples');
    else
        ylabel(ax, '');
    end

    [rhat, ess] = get_param_diagnostics(R, pidx);

    clean_name = strrep(x_label, ' (ka)', '');
    clean_name = strrep(clean_name, ' (kyr)', '');
    clean_name = strrep(clean_name, ' (mm ka^{-1})', '');

    if show_ylabel
        legend(ax, [h_truth h_med], {'Synthetic truth', 'Posterior median'}, ...
            'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
    end

end


function acc = get_acceptance_rate(R)

    acc = NaN;
    if isfield(R, 'summary')
        if isfield(R.summary, 'acceptance_rate_mean')
            acc = R.summary.acceptance_rate_mean;
        elseif isfield(R.summary, 'mean_acceptance_rate')
            acc = R.summary.mean_acceptance_rate;
        elseif isfield(R.summary, 'acceptance_rate_by_chain')
            acc = mean(R.summary.acceptance_rate_by_chain, 'omitnan');
        elseif isfield(R.summary, 'acceptance_rate')
            acc = mean(R.summary.acceptance_rate, 'omitnan');
        end
    end

end


function [rhat, ess] = get_param_diagnostics(R, pidx)

    rhat = NaN;
    ess = NaN;

    if isfield(R, 'summary') && isfield(R.summary, 'diagnostics')
        D = R.summary.diagnostics;

        if isfield(D, 'split_rhat') && numel(D.split_rhat) >= pidx
            rhat = D.split_rhat(pidx);
        elseif isfield(D, 'rhat') && numel(D.rhat) >= pidx
            rhat = D.rhat(pidx);
        end

        if isfield(D, 'ess_bulk') && numel(D.ess_bulk) >= pidx
            ess = D.ess_bulk(pidx);
        end
    end

end


function vals = local_percentiles(x, pct)

    x = x(:);
    x = x(isfinite(x));

    vals = NaN(size(pct));
    if isempty(x)
        return
    end

    x = sort(x);
    n = numel(x);

    for ii = 1:numel(pct)
        p = pct(ii);
        if p <= 0
            vals(ii) = x(1);
        elseif p >= 100
            vals(ii) = x(end);
        else
            pos = 1 + (n - 1) .* p ./ 100;
            lo = floor(pos);
            hi = ceil(pos);
            if lo == hi
                vals(ii) = x(lo);
            else
                vals(ii) = x(lo) + (x(hi) - x(lo)) .* (pos - lo);
            end
        end
    end

end


function c = lighten_colour(c0, amount)

    amount = max(0, min(1, amount));
    c = c0 + (1 - c0) .* amount;
    c = max(0, min(1, c));

end


function col = figure_colours()

    col = struct();
    col.mc_rejected = [0.70 0.70 0.70];
    col.mc_accepted = [0.18 0.45 0.70];
    col.mcmc = [0.85 0.37 0.10];
    col.posterior = [0.35 0.35 0.35];
    col.truth = [0.10 0.10 0.10];

    col.param1 = [0.12 0.47 0.71];
    col.param2 = [0.20 0.63 0.17];
    col.param3 = [0.89 0.47 0.20];

end
