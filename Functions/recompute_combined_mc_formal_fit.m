%
% combined = recompute_combined_mc_formal_fit(combined,core,transect,core_data,transect_data,model_inputs)
%
% Re-evaluates formal fit scores and acceptance across all observations in a
% combined core+transect MC run, using the already-computed predictions.
%
% Part of the iceHIST model suite.
%
%
%%
function combined = recompute_combined_mc_formal_fit(combined,core,transect,core_data,transect_data,model_inputs)

    data = [core_data(:); transect_data(:)];
    n_core = numel(core_data);
    n_transect = numel(transect_data);

    fields = {'predN_10','predN_14','predN_26'};
    predictions = struct();

    for k = 1:numel(fields)
        f = fields{k};

        if isfield(core,f)
            core_pred = core.(f);
            n_iterations = size(core_pred,1);
        elseif isfield(transect,f)
            n_iterations = size(transect.(f),1);
            core_pred = NaN(n_iterations,n_core);
        else
            continue
        end

        if ~isfield(core,f)
            core_pred = NaN(n_iterations,n_core);
        end

        if isfield(transect,f)
            transect_pred = transect.(f);
        else
            transect_pred = NaN(n_iterations,n_transect);
        end

        predictions.(f) = [core_pred,transect_pred];
    end

    formal = add_formal_fit_to_results(predictions,data,model_inputs);

    suffixes = {'10','14','26','1014','1026','all'};
    metrics = {'chi2','rchi2','logL','nobs','accepted'};

    for m = 1:numel(metrics)
        for s = 1:numel(suffixes)
            f = [metrics{m} '_' suffixes{s}];
            if isfield(formal,f)
                combined.(f) = formal.(f);
            end
        end
    end

    if isfield(formal,'accepted_10'), combined.accepted_N10 = formal.accepted_10; end
    if isfield(formal,'accepted_14'), combined.accepted_N14 = formal.accepted_14; end
    if isfield(formal,'accepted_26'), combined.accepted_N26 = formal.accepted_26; end
    if isfield(formal,'fit_options'), combined.fit_options = formal.fit_options; end

end
