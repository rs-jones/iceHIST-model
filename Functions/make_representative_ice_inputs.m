
function test_inputs = make_representative_ice_inputs(test_inputs)

    % Convert user-facing bounds to representative midpoint values so the
    % optional diagnostic block can call make_ice_surface_history directly.
    % The Monte Carlo wrapper performs the full random sampling during model
    % runs; this helper is only for plotting one illustrative history.

    if isfield(test_inputs,'start_time_bnds') && ~isempty(test_inputs.start_time_bnds)
        test_inputs.rand_start_t = mean(test_inputs.start_time_bnds);
    end

    if isfield(test_inputs,'thinning_rate_bnds') && ~isempty(test_inputs.thinning_rate_bnds)
        test_inputs.rand_thinning_rate = mean(test_inputs.thinning_rate_bnds);
    end

    if isfield(test_inputs,'thinning_end_bnds') && ~isempty(test_inputs.thinning_end_bnds)
        test_inputs.rand_thinning_end = mean(test_inputs.thinning_end_bnds);
    end

    if isfield(test_inputs,'initial_ice_surface_bnds') && ~isempty(test_inputs.initial_ice_surface_bnds)
        test_inputs.rand_initial_ice_surface_m = mean(test_inputs.initial_ice_surface_bnds);
    end

    if isfield(test_inputs,'baseline_bnds') && ~isempty(test_inputs.baseline_bnds)
        test_inputs.rand_baseline_m = mean(test_inputs.baseline_bnds);
    end

    if isfield(test_inputs,'amplitude_bnds') && ~isempty(test_inputs.amplitude_bnds)
        test_inputs.rand_amplitude_m = mean(test_inputs.amplitude_bnds);
    end

    if isfield(test_inputs,'period_bnds') && ~isempty(test_inputs.period_bnds)
        test_inputs.rand_period_ka = mean(test_inputs.period_bnds);
    end

    if isfield(test_inputs,'phase_bnds') && ~isempty(test_inputs.phase_bnds)
        test_inputs.rand_phase = mean(test_inputs.phase_bnds);
    end

    if isfield(test_inputs,'stages') && ~isempty(test_inputs.stages)
        for s = 1:numel(test_inputs.stages)
            if isfield(test_inputs.stages(s),'duration_bnds') && ~isempty(test_inputs.stages(s).duration_bnds)
                test_inputs.stages(s).duration_ka = mean(test_inputs.stages(s).duration_bnds);
            end
            if isfield(test_inputs.stages(s),'rate_bnds') && ~isempty(test_inputs.stages(s).rate_bnds)
                test_inputs.stages(s).rate_mka = mean(test_inputs.stages(s).rate_bnds);
            end
            if isfield(test_inputs.stages(s),'delta_bnds') && ~isempty(test_inputs.stages(s).delta_bnds)
                test_inputs.stages(s).delta_m = mean(test_inputs.stages(s).delta_bnds);
            end
        end
    end

    if isfield(test_inputs,'ice_history_mode') && strcmpi(test_inputs.ice_history_mode,'imported')
        test_inputs.rand_imported_index = 1;
    end

end
