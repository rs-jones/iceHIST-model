% infer_fm_options.m
function fm_options = infer_fm_options(model_inputs)

    fm_options = struct();

    % Time-dependent scaling should still be an explicit scientific choice.
    if isfield(model_inputs,'time_dependent_scaling') && ~isempty(model_inputs.time_dependent_scaling)
        fm_options.time_dependent_scaling = logical(model_inputs.time_dependent_scaling);
    else
        fm_options.time_dependent_scaling = false;
    end

    % Infer whether cover is genuinely time-dependent, not just state-dependent.
    fm_options.time_dependent_cover = has_time_dependent_field( ...
        model_inputs, {'cover','snow','ice'}, ...
        {'history','series','time_series','timeseries','through_time','_t'} );

    % Infer whether erosion rate varies through time.
    % Constant erosion bounds do not count.
    fm_options.time_dependent_erosion = has_time_dependent_field( ...
        model_inputs, {'erosion','ero'}, ...
        {'history','series','time_series','timeseries','through_time','_t'} );

    fm_options.use_full_intervals = ...
        fm_options.time_dependent_scaling || ...
        fm_options.time_dependent_cover || ...
        fm_options.time_dependent_erosion;

end


function tf = has_time_dependent_field(s, topic_keywords, time_keywords)

    tf = false;
    f = fieldnames(s);

    for i = 1:numel(f)
        this_name = lower(f{i});

        has_topic = any(cellfun(@(x) contains(this_name,x), topic_keywords));
        has_time  = any(cellfun(@(x) contains(this_name,x), time_keywords));

        if has_topic && has_time && ~isempty(s.(f{i}))
            tf = true;
            return
        end
    end
end