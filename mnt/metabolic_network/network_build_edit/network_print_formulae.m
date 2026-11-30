% NETWORK_PRINT_FORMULAE Convert a network structure into reaction formulae
%
% all_result = network_print_formulae(network,actions,metabolites,all_reversible )
%
% Convert a network structure into reaction formulae
% (to build a network structure from a reaction list, use network_build_from_sum_formulae_list
%  to build a network structure from a reaction list in an SBtab file, use network_build_from_sum_formulae)
%
% actions, metabolites (optional): names to be used in the formulae
% (column lists of strings)
%
% Non-integer stoichiometric coefficients are written with 7 significant digits, without exponent
% notation (since 2026-11-30; before with 2 decimals, e.g. '0.00' for 0.0042, so that biomass
% reactions lost precision in SBtab files)
%
% See also: network_build_from_sum_formulae

function all_result = network_print_formulae(network,actions,metabolites,all_reversible)

eval(default('all_reversible','1'));
if ~exist('actions','var'), actions=[]; end
if ~exist('metabolites','var'), metabolites=network.metabolites; end
if find(cellfun('length',metabolites) ==0)
  error('Empty metabolite name');
end

if isempty(actions)
  actions=network.actions;
end

if ~isfield(network,'reversible')
  all_reversible = 1;
end

if all_reversible
  network.reversible = ones(size(network.actions));
end

all_result = {};
for i=1:length(actions)
  result = '';
  %  result =  [result sprintf('%i:\t',i)];
  %  result =  [result sprintf('%s:\t',actions{i})];
  it = label_names(actions{i}, network.actions);
  dum = find(network.N(:,it)<0);
  for j=1:length(dum);
    if j>1, result = [result  sprintf(' + ') ];  end
    coeff =  full(abs(network.N(dum(j),it)));
    if coeff ~= 1
      if coeff == ceil(coeff)
        result = [result sprintf('%d ',coeff) ];
      else
        result = [result coefficient_string(coeff) ' '];
      end
    end
    result = [result sprintf('%s', metabolites{dum(j)}) ];
  end

  if network.reversible(it)
    result = [result  sprintf(' <=> ')];
  else
    result = [result sprintf(' => ') ];
  end

  dum = find(network.N(:,it)>0);
  for j=1:length(dum);
    if j>1, result = [result  sprintf(' + ') ]; end
    coeff = full(network.N(dum(j),it));
    if coeff ~= 1
      if coeff == ceil(coeff)
        result = [result sprintf('%d ',coeff) ];
      else
        result = [result coefficient_string(coeff) ' '];
      end
    end
    result = [result sprintf('%s', metabolites{dum(j)}) ];
  end

  all_result{i,1} = result;
end


function s = coefficient_string(coeff)
% 7 significant digits, fixed-point notation, trailing zeros removed (e.g. 0.004213, 1.496, 59.81)
digits = max(0, 6 - floor(log10(abs(coeff))));
s = sprintf('%.*f', digits, coeff);
if contains(s, '.'), s = regexprep(regexprep(s, '0+$', ''), '\.$', ''); end
