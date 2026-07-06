%
% fm_options = add_inheritance_to_options(fm_options,model_inputs,n)
%
% Adds inherited / initial nuclide concentrations for scenario n to the
% forward-model options structure. The forward model then decays this initial
% inventory from the model start time to the present and adds it to predicted
% concentrations.
%
% User-facing inputs can be supplied as sampled random arrays:
%   rand_inheritance10
%   rand_inheritance14
%   rand_inheritance26
%
% or as fixed fields:
%   inheritance10
%   inheritance14
%   inheritance26
%
% Units are atoms g^-1.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function fm_options = add_inheritance_to_options(fm_options,model_inputs,n)

  if nargin < 1 || isempty(fm_options)
      fm_options = struct();
  end
  if nargin < 2 || isempty(model_inputs)
      return
  end
  if nargin < 3 || isempty(n)
      n = 1;
  end

  fm_options.inheritance10 = get_scenario_value(model_inputs,{'rand_inheritance10','inheritance10','N10_inherited'},n,0);
  fm_options.inheritance14 = get_scenario_value(model_inputs,{'rand_inheritance14','inheritance14','N14_inherited'},n,0);
  fm_options.inheritance26 = get_scenario_value(model_inputs,{'rand_inheritance26','inheritance26','N26_inherited'},n,0);

  if isfield(model_inputs,'initial_inventory_mode') && ~isempty(model_inputs.initial_inventory_mode)
      fm_options.initial_inventory_mode = model_inputs.initial_inventory_mode;
  elseif any([fm_options.inheritance10,fm_options.inheritance14,fm_options.inheritance26] ~= 0)
      fm_options.initial_inventory_mode = 'sampled';
  else
      fm_options.initial_inventory_mode = 'zero';
  end

end


function value = get_scenario_value(s,field_aliases,n,default_value)

  value = default_value;

  for ii = 1:numel(field_aliases)
      f = field_aliases{ii};

      if isfield(s,f) && ~isempty(s.(f))
          x = s.(f);

          if isnumeric(x)
              if isscalar(x)
                  value = x;
              else
                  value = x(n);
              end
          else
              value = x;
          end

          return
      end
  end

end
