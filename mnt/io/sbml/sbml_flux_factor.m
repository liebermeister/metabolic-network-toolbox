function f = sbml_flux_factor(s)

% f = sbml_flux_factor(s)
%
% s: SBML model struct (TranslateSBML).
% Factor from the unit of the local parameters reference_flux to mM/s (NaN if unknown).
% Without unit (e.g. files without unit definitions), mM/s is assumed (factor 1).

units = {};
for it = 1:length(s.reaction)
  lp = reaction_local_parameters(s.reaction(it));
  for itt = 1:length(lp)
    if strcmp(lp(itt).id, 'reference_flux') && isfield(lp(itt), 'units')
      units{end+1} = lp(itt).units;
    end
  end
end
units = unique(units);
f = 1;
if isempty(units) || (length(units) == 1 && isempty(units{1})), return; end
if length(units) > 1, f = nan; return; end
f = nan;
if ~isfield(s, 'unitDefinition') || isempty(s.unitDefinition), return; end
k = find(strcmp({s.unitDefinition.id}, units{1}));
if isempty(k), return; end
u = s.unitDefinition(k(1)).unit;
% the unit must be (amount of substance) / (volume * time)
expected = struct('mole', 1, 'litre', -1, 'second', -1);
if length(u) ~= 3, return; end
f = 1;
for it = 1:3
  kind = u(it).kind; if strcmp(kind, 'liter'), kind = 'litre'; end
  if ~isfield(expected, kind) || double(u(it).exponent) ~= expected.(kind), f = nan; return; end
  scale = double(u(it).multiplier) * 10^double(u(it).scale);
  if strcmp(kind, 'mole'), scale = 1000 * scale; end   % mol -> mmol
  f = f * scale ^ double(u(it).exponent);
end


% -------------------------------------------------------------------

function lp = reaction_local_parameters(reaction)

lp = [];
kl = reaction.kineticLaw;
if isempty(kl), return; end
if isfield(kl,'localParameter'), lp = kl.localParameter; else, lp = kl.parameter; end

% (Moved from sbml_to_sbtab on 2026-11-28; used by sbml_network_state_load.)
