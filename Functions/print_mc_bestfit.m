%
% print_mc_bestfit(MC_results)
%
% Prints the minimum-chi-square MC scenario recorded in MC_results.bestfit,
% followed by concentration-consistency and formal-acceptance counts.
% Reports model-specific scalar/short-vector parameters and, where available,
% sample-level predicted and measured concentrations, residuals and residuals
% normalised by analytical uncertainty.
%
% Does not select a scenario, recalculate fit criteria, or modify MC_results.
%
% Part of the iceHIST model suite.
%
%
%%
function print_mc_bestfit(MC_results)

    if ~isstruct(MC_results) || ~isfield(MC_results,'bestfit') || ...
            ~isstruct(MC_results.bestfit)
        error('print_mc_bestfit:MissingSummary', ...
            'MC_results.bestfit is missing.');
    end

    b = MC_results.bestfit;

    fprintf('\n------------------------------------------------------------\n');
    fprintf('iceHIST - BEST-FITTING MONTE CARLO SCENARIO\n');
    fprintf('------------------------------------------------------------\n');
    fprintf('Best fit:   Lowest chi-square among evaluated scenarios; may still fit poorly.\n');
    fprintf('Consistent: Predicted concentrations overlap measured uncertainty ranges.\n');
    fprintf('Accepted:   Passes the selected formal MC fit criterion.\n');
    fprintf('------------------------------------------------------------\n');

    if isfield(MC_results,'model_family') && ~isempty(MC_results.model_family)
        fprintf('Model family:      %s\n',char(string(MC_results.model_family)));
    end
    if isfield(MC_results,'data_type') && ~isempty(MC_results.data_type)
        fprintf('Data type:         %s\n',char(string(MC_results.data_type)));
    end

    if ~isfield(b,'index') || isempty(b.index)
        fprintf('Best fit:          unavailable (no finite fit score)\n');
    else
        fprintf('Scenario index:    %d\n',b.index);
        if isfield(b,'source')
            fprintf('Fit source:        %s\n',char(string(b.source)));
        end
        if isfield(b,'criterion')
            fprintf('Ranking criterion: %s\n',char(string(b.criterion)));
        end
        print_fit_metric(b,'chi2','Chi-square');
        print_fit_metric(b,'rchi2','Reduced chi-square');
        print_fit_metric(b,'logL','Log-likelihood');

        if isfield(b,'consistent')
            fprintf('Consistent:        %s\n',yes_no(b.consistent));
        end
        if isfield(b,'accepted')
            fprintf('Accepted:          %s\n',yes_no(b.accepted));
        end

        if isfield(b,'parameters') && isstruct(b.parameters)
            names = fieldnames(b.parameters);
            if ~isempty(names)
                fprintf('\nScenario parameters and diagnostics:\n');
                for k = 1:numel(names)
                    value = b.parameters.(names{k});
                    if (isnumeric(value) || islogical(value)) && ...
                            isreal(value) && ~isempty(value)
                        if isscalar(value)
                            fprintf('  %-30s %g\n',names{k},value);
                        elseif isvector(value) && numel(value)<=12
                            fprintf('  %-30s %s\n',names{k},mat2str(value,5));
                        end
                    elseif (ischar(value) || (isstring(value) && isscalar(value)))
                        fprintf('  %-30s %s\n',names{k},char(value));
                    end
                end
            end
        end

        for part = {'core','transect'}
            this_part = part{1};
            if isfield(b,this_part) && isstruct(b.(this_part))
                print_concentrations(this_part,b.(this_part));
            end
        end
    end

    fprintf('\nConcentration consistency and formal acceptance:\n');

    if isfield(MC_results,'consistent') && isstruct(MC_results.consistent)
        c = MC_results.consistent;
        if isfield(c,'n_consistent') && isfield(c,'n_total')
            fprintf('  Consistent: %d / %d scenarios\n', ...
                c.n_consistent,c.n_total);
        end
        if isfield(c,'criterion')
            if strcmp(char(string(c.criterion)),'existing_consistent_N_flags')
                fprintf('  Consistency rule: Existing nuclide-specific uncertainty-overlap tests\n');
            else
                fprintf('  Consistency rule: %s\n',char(string(c.criterion)));
            end
        end
    end

    if isfield(MC_results,'accepted') && isstruct(MC_results.accepted)
        a = MC_results.accepted;
        if isfield(a,'n_accepted') && isfield(a,'n_total')
            fprintf('  Accepted:   %d / %d scenarios\n', ...
                a.n_accepted,a.n_total);
        end
        if isfield(a,'acceptance_mode')
            fprintf('  Acceptance mode: %s\n',char(string(a.acceptance_mode)));
        end
        if isfield(a,'combine_mode')
            fprintf('  Combination rule: %s\n',char(string(a.combine_mode)));
        end
    end
    fprintf('------------------------------------------------------------\n\n');

end


function print_fit_metric(b,field,label)
    if isfield(b,field) && isnumeric(b.(field)) && isscalar(b.(field))
        fprintf('%-19s %.6g\n',[label ':'],b.(field));
    end
end


function print_concentrations(part,predictions)

    labels = {'N10','N14','N26'};
    nuclides = {'10Be','14C','26Al'};

    fprintf('\n%s sample concentrations (atoms/g):\n',upper(part));
    fprintf('  %-7s %-7s %14s %14s %14s %11s %10s\n', ...
        'Sample','Nuclide','Measured','Predicted','P - M','Diff (%)','(P-M)/sigma');

    n_printed = 0;
    for k = 1:numel(labels)
        if ~isfield(predictions,labels{k}) || ...
                ~isstruct(predictions.(labels{k}))
            continue
        end

        p = predictions.(labels{k});
        needed = {'predicted','measured','sigma'};
        if ~all(isfield(p,needed))
            continue
        end

        n = min([numel(p.predicted),numel(p.measured),numel(p.sigma)]);
        for j = 1:n
            measured = p.measured(j);
            predicted = p.predicted(j);
            sigma = p.sigma(j);

            % Only report actual, finite measurements with valid uncertainty
            if ~isfinite(measured) || ~isfinite(sigma) || sigma<=0
                continue
            end

            residual = predicted - measured;
            pct = NaN;
            if measured ~= 0
                pct = 100 .* residual ./ measured;
            end
            std_residual = residual ./ sigma;

            fprintf('  %-7d %-7s %14.3f %14.3f %14.3f %11.2f %10.2f\n', ...
                j,nuclides{k},measured,predicted,residual,pct,std_residual);
            n_printed = n_printed + 1;
        end
    end

    if n_printed == 0
        fprintf('  No valid sample-level measurements available in summary.\n');
    end
end


function result = yes_no(tf)
    if islogical(tf) && isscalar(tf) && tf
        result = 'Yes';
    else
        result = 'No';
    end
end
