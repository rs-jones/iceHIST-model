%
% MC_results = summarise_mc_results(MC_results)
%
% Adds compact, user-accessible bestfit, consistent and accepted summaries
% after an iceHIST Monte Carlo run. Does not recalculate fit statistics,
% modify scenario sampling, or change existing bestfits_* arrays.
%
% Part of the iceHIST model suite.
%
%
%%
function MC_results = summarise_mc_results(MC_results)

    % The combined score is authoritative for joint core+transect runs
    if isfield(MC_results,'bestfits_combined')
        source = 'bestfits_combined';
    elseif isfield(MC_results,'bestfits_core')
        source = 'bestfits_core';
    elseif isfield(MC_results,'bestfits_transect')
        source = 'bestfits_transect';
    else
        error('summarise_mc_results:MissingResults', ...
            'Expected bestfits_core, bestfits_transect or bestfits_combined.');
    end

    bf = MC_results.(source);
    if ~isfield(bf,'chi2_all')
        error('summarise_mc_results:MissingFit', ...
            '%s has no formal chi2_all field.',source);
    end

    scores = bf.chi2_all(:);
    n = numel(scores);
    finite_scores = scores;
    finite_scores(~isfinite(finite_scores)) = Inf;

    MC_results.bestfit = struct();
    MC_results.bestfit.index = [];
    MC_results.bestfit.criterion = 'chi2_all';
    MC_results.bestfit.source = source;
    MC_results.bestfit.score = NaN;
    MC_results.bestfit.chi2 = NaN;
    MC_results.bestfit.rchi2 = NaN;
    MC_results.bestfit.logL = NaN;
    MC_results.bestfit.consistent = false;
    MC_results.bestfit.accepted = false;
    MC_results.bestfit.parameters = struct();
    MC_results.bestfit.diagnostics = struct();

    % Determine which nuclides have actual observations
    has_obs = false(1,3);
    if isfield(MC_results,'core_data')
        has_obs = has_obs | observed_nuclides(MC_results.core_data);
    end
    if isfield(MC_results,'transect_data')
        has_obs = has_obs | observed_nuclides(MC_results.transect_data);
    end

    consistent = true(n,1);
    flags = {'consistent_N10','consistent_N14','consistent_N26'};
    for k = 1:3
        if ~has_obs(k)
            continue
        end
        if isfield(bf,flags{k}) && numel(bf.(flags{k})) == n
            consistent = consistent & logical(reshape(bf.(flags{k}),[],1));
        else
            % Missing required flag cannot count as consistency
            consistent(:) = false;
            warning('summarise_mc_results:MissingConsistency', ...
                'Missing %s in %s.',flags{k},source);
        end
    end
    if ~any(has_obs)
        consistent(:) = false;
    end

    MC_results.consistent = make_mask_summary(consistent);
    MC_results.consistent.n_consistent = MC_results.consistent.n_selected;
    MC_results.consistent.fraction_consistent = MC_results.consistent.fraction_selected;
    MC_results.consistent.criterion = 'existing_consistent_N_flags';
    MC_results.consistent.sigma_multiplier = 1;
    MC_results.consistent.note = ['Based on original consistent_N* flags; ' ...
        'transect flags may reflect the configured consistency_rule.'];
    MC_results.consistent.nuclides = {'10Be','14C','26Al'};
    MC_results.consistent.nuclides = MC_results.consistent.nuclides(has_obs);

    if isfield(bf,'accepted_all') && numel(bf.accepted_all) == n
        accepted = logical(bf.accepted_all(:));
    else
        accepted = false(n,1);
        warning('summarise_mc_results:MissingAcceptance', ...
            'Missing accepted_all in %s.',source);
    end

    MC_results.accepted = make_mask_summary(accepted);
    MC_results.accepted.n_accepted = MC_results.accepted.n_selected;
    MC_results.accepted.fraction_accepted = MC_results.accepted.fraction_selected;
    MC_results.accepted.criterion = 'accepted_all';
    MC_results.accepted.acceptance_mode = 'unknown';
    MC_results.accepted.combine_mode = 'unknown';
    if isfield(MC_results,'model_inputs')
        inputs = MC_results.model_inputs;
        if isfield(inputs,'acceptance_mode') && ~isempty(inputs.acceptance_mode)
            MC_results.accepted.acceptance_mode = char(inputs.acceptance_mode);
        end
        if isfield(inputs,'combine_mode') && ~isempty(inputs.combine_mode)
            MC_results.accepted.combine_mode = char(inputs.combine_mode);
        end
    end
    if isfield(bf,'fit_options') && isstruct(bf.fit_options)
        if strcmp(MC_results.accepted.acceptance_mode,'unknown') && ...
                isfield(bf.fit_options,'acceptance_mode')
            MC_results.accepted.acceptance_mode = char(bf.fit_options.acceptance_mode);
        end
        if strcmp(MC_results.accepted.combine_mode,'unknown') && ...
                isfield(bf.fit_options,'combine_mode')
            MC_results.accepted.combine_mode = char(bf.fit_options.combine_mode);
        end
    end

    % No arbitrary scenario-1 fallback when every score is invalid
    if all(isinf(finite_scores))
        warning('summarise_mc_results:NoFiniteFit', ...
            'No finite chi2_all found in %s; bestfit.index is empty.',source);
        return
    end

    [~,idx] = min(finite_scores);
    MC_results.bestfit.index = idx;
    MC_results.bestfit.score = scores(idx);
    MC_results.bestfit.chi2 = scores(idx);
    MC_results.bestfit.rchi2 = field_at(bf,'rchi2_all',idx);
    MC_results.bestfit.logL = field_at(bf,'logL_all',idx);
    MC_results.bestfit.consistent = consistent(idx);
    MC_results.bestfit.accepted = accepted(idx);

    % Combined bestfits_* contain scores but generally not scenario
    % parameters/predictions; these remain in the matched core/transect
    % result structures at the same original simulation index.
    if isfield(MC_results,'bestfits_core')
        core = MC_results.bestfits_core;
        MC_results.bestfit.parameters = extract_scenario_fields(core,idx,n);
        MC_results.bestfit.core = extract_predictions(core, ...
            get_data_or_empty(MC_results,'core_data'),idx);
    end
    if isfield(MC_results,'bestfits_transect')
        transect = MC_results.bestfits_transect;
        if ~isfield(MC_results,'bestfits_core')
            MC_results.bestfit.parameters = extract_scenario_fields(transect,idx,n);
        end
        MC_results.bestfit.transect = extract_predictions(transect, ...
            get_data_or_empty(MC_results,'transect_data'),idx);
    end
    % Preserve sampled history parameters also carried in model_inputs,
    % without copying full histories or all iterations into the summary.
    if isfield(MC_results,'model_inputs')
        sampled = extract_random_fields(MC_results.model_inputs,idx,n);
        names = fieldnames(sampled);
        for kk = 1:numel(names)
            if ~isfield(MC_results.bestfit.parameters,names{kk})
                MC_results.bestfit.parameters.(names{kk}) = sampled.(names{kk});
            end
        end
    end
    sampled = extract_random_fields(MC_results,idx,n);
    names = fieldnames(sampled);
    for kk = 1:numel(names)
        if ~isfield(MC_results.bestfit.parameters,names{kk})
            MC_results.bestfit.parameters.(names{kk}) = sampled.(names{kk});
        end
    end

    for dname = {'time_exposed','time_buried','exposure_duration_ka','burial_duration_ka'}
        key = dname{1};
        if isfield(MC_results.bestfit.parameters,key)
            MC_results.bestfit.diagnostics.(key) = MC_results.bestfit.parameters.(key);
        end
    end

end


function summary = make_mask_summary(mask)
    mask = logical(mask(:));
    summary.mask = mask;
    summary.indices = find(mask);
    summary.n_total = numel(mask);
    summary.n_selected = nnz(mask);
    summary.fraction_selected = nnz(mask)/max(numel(mask),1);
end


function observed = observed_nuclides(data)
    observed = false(1,3);
    if ~iscell(data)
        return
    end
    names = {'nuclide10','nuclide14','nuclide26'};
    meas = {'N10','N14','N26'};
    sig = {'dN10','dN14','dN26'};
    for j = 1:numel(data)
        d = data{j};
        if ~isstruct(d), continue, end
        for k = 1:3
            if isfield(d,names{k}) && isequal(d.(names{k}),1) && ...
                    isfield(d,meas{k}) && isfield(d,sig{k}) && ...
                    isscalar(d.(meas{k})) && isfinite(d.(meas{k})) && ...
                    isscalar(d.(sig{k})) && isfinite(d.(sig{k})) && d.(sig{k}) > 0
                observed(k) = true;
            end
        end
    end
end


function value = field_at(s,field,idx)
    value = NaN;
    if isfield(s,field)
        v = s.(field);
        if (isnumeric(v) || islogical(v)) && numel(v) >= idx
            value = v(idx);
        end
    end
end


function data = get_data_or_empty(s,field)
    data = {};
    if isfield(s,field)
        data = s.(field);
    end
end


function params = extract_scenario_fields(bf,idx,n)
    params = struct();
    fields = fieldnames(bf);
    excluded = {'data','model_inputs','fm_options','driver','model_interval', ...
        'n_iterations','DOF','model_type','data_type'};
    for k = 1:numel(fields)
        f = fields{k};
        if ismember(f,excluded) || ...
                ~isempty(regexp(f,'^(predN_|chi2_|rchi2_|rChi2_|logL_|nobs_|accepted_|consistent_|misfit_)','once'))
            continue
        end
        v = bf.(f);
        if ~(isnumeric(v) || islogical(v)) || isempty(v)
            continue
        end
        if isvector(v) && numel(v)==n
            params.(f) = v(idx);
        elseif ~isvector(v) && size(v,1)==n
            params.(f) = v(idx,:);
        end
    end
    % A few engines store a scenario descriptor as one cell per iteration
    for k = 1:numel(fields)
        key = fields{k};
        if isfield(params,key) || ismember(key,excluded)
            continue
        end
        v = bf.(key);
        if iscell(v) && isvector(v) && numel(v)==n && ...
                ~strncmp(key,'pred',4)
            params.(key) = v{idx};
        end
    end
end


function out = extract_predictions(bf,data,idx)
    out = struct();
    defs = {'10','N10','dN10','predN_10'; ...
            '14','N14','dN14','predN_14'; ...
            '26','N26','dN26','predN_26'};
    nsamp = numel(data);
    for k = 1:size(defs,1)
        key = ['N' defs{k,1}];
        predfield = defs{k,4};
        predicted = NaN(1,nsamp);
        if isfield(bf,predfield)
            p = bf.(predfield);
            if size(p,1) >= idx
                values = p(idx,:);
                predicted(1:min(numel(values),nsamp)) = ...
                    values(1:min(numel(values),nsamp));
            end
        end
        measured = NaN(1,nsamp);
        sigma = NaN(1,nsamp);
        for j = 1:nsamp
            d = data{j};
            if ~isstruct(d), continue, end
            if isfield(d,defs{k,2}) && isfield(d,defs{k,3})
                measured(j) = d.(defs{k,2});
                sigma(j) = d.(defs{k,3});
            end
        end
        out.(key).predicted = predicted;
        out.(key).measured = measured;
        out.(key).sigma = sigma;
        out.(key).residual = predicted - measured;
        out.(key).residual_sigma = (predicted - measured) ./ sigma;
    end
end


function params = extract_random_fields(s,idx,n)
    params = struct();
    fields = fieldnames(s);
    for k = 1:numel(fields)
        key = fields{k};
        if ~strncmp(key,'rand_',5)
            continue
        end
        v = s.(key);
        if ~(isnumeric(v) || islogical(v))
            continue
        end
        if isvector(v) && numel(v)==n
            params.(key) = v(idx);
        elseif ismatrix(v) && ~isvector(v) && size(v,1)==n
            params.(key) = v(idx,:);
        end
    end
end
