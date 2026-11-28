function [network,c,v,dmu,keq,theta,units] = sbtab_network_state_load(filename)

% [network,c,v,dmu,keq,theta] = sbtab_network_state_load(filename)
%
% Load 'network' data structure, concentration vector 'c', and flux vector 'v' from SBtab file
% (and, optionally, reaction Gibbs free energies 'dmu' and equilibrium constants 'keq'; empty if not in the file)
%
% filename: SBtab file name or SBtab document object
% Tables: MetaboliteConcentration, Flux, ReactionGibbsFreeEnergy, EquilibriumConstant (TableIDs).
% If the table MetaboliteConcentration or Flux is missing, c or v is a vector of NaN values (with a warning).
% Equilibrium constants are converted to the standard concentration 1 mM, from the standard concentration
% declared in the table EquilibriumConstant (table attribute StandardConcentration; if missing, an error is raised).
% Concentrations are converted to mM, from the unit given by the table attribute Unit or the column Unit of the
% table MetaboliteConcentration (if neither is given, mM is assumed, with a warning). Fluxes are converted to mM/s,
% from the unit given by the table attribute Unit or the column Unit of the table Flux (e.g. 'uM/min';
% if neither is given, mM/s is assumed, with a warning). Gibbs free energies of reaction are converted to kJ/mol
% (table attribute or column Unit; e.g. 'J/mol' or 'kcal/mol'; if neither is given, kJ/mol is assumed, with a
% warning). Unknown units and different units within one Unit column give an error.
% units (since 2026-11-28): the units declared in the file, before conversion (struct with fields concentration,
% flux, dmu (energy unit), keq_standard_concentration; '' if not declared), e.g. for callers that require declared units
% Water is kept in the stoichiometric matrix (unlike in sbtab_to_network, whose default is to
% remove it), since the state (concentrations, Gibbs free energies, equilibrium constants) refers
% to the reaction formulas as written in the file.

sbtab = sbtab_get(filename);
units = struct('concentration', '', 'flux', '', 'dmu', '', 'keq_standard_concentration', '');

network = sbtab_to_network(sbtab, struct('omit_water',0));
table_names = sbtab_document_get_table_names(sbtab);
for tn = column(intersect({'MetaboliteConcentration','Flux','ReactionGibbsFreeEnergy','EquilibriumConstant'}, table_names))'
  sbtab_table_check_linear_scale(sbtab_document_get_table(sbtab, tn{1}), ['table ' tn{1}]);
end

c = nan(length(network.metabolites),1);
if any(strcmp('MetaboliteConcentration', table_names))
  sbtab_c = sbtab_to_struct(sbtab_document_get_table(sbtab,'MetaboliteConcentration'),'column');
  ll = label_names(network.metabolites,sbtab_c.Metabolite);
  c(ll~=0) = cell_string2num(sbtab_c.Value(ll(ll~=0)));
  % concentration unit: table attribute Unit or column Unit (default, if neither is given: mM);
  % values are converted to mM
  c_table_attributes = sbtab_table_get_attributes(sbtab_document_get_table(sbtab,'MetaboliteConcentration'));
  c_unit = '';
  if isfield(c_table_attributes,'Unit'),
    c_unit = c_table_attributes.Unit;
  elseif isfield(sbtab_c,'Unit')
    col_units = setdiff(unique(sbtab_c.Unit(ll(ll~=0))), {''});
    if length(col_units) > 1, error('Different concentration units in table MetaboliteConcentration: %s', strjoin(column(col_units)', ', ')); end
    if length(col_units), c_unit = col_units{1}; end
  end
  units.concentration = c_unit;
  if ~isempty(c_unit)
    c = concentration_unit_in_mM(c_unit, 'table MetaboliteConcentration') * c;
  else
    warning('The table MetaboliteConcentration declares no unit; values are read as mM');
  end
else
  warning('No metabolite concentrations found in file');
end

v = nan(length(network.actions),1);
if any(strcmp('Flux', table_names))
  sbtab_v = sbtab_to_struct(sbtab_document_get_table(sbtab,'Flux'), 'column');
  ll = label_names(network.actions,sbtab_v.Reaction);
  v(ll~=0) = cell_string2num(sbtab_v.Value(ll(ll~=0)));
  % flux unit: table attribute Unit or column Unit (default, if neither is given: mM/s);
  % values are converted to mM/s
  v_table_attributes = sbtab_table_get_attributes(sbtab_document_get_table(sbtab,'Flux'));
  v_unit = '';
  if isfield(v_table_attributes,'Unit'),
    v_unit = v_table_attributes.Unit;
  elseif isfield(sbtab_v,'Unit')
    col_units = setdiff(unique(sbtab_v.Unit(ll(ll~=0))), {''});
    if length(col_units) > 1, error('Different flux units in table Flux: %s', strjoin(column(col_units)', ', ')); end
    if length(col_units), v_unit = col_units{1}; end
  end
  units.flux = v_unit;
  if ~isempty(v_unit)
    v = flux_unit_in_mM_per_s(v_unit, 'table Flux') * v;
  else
    warning('The table Flux declares no unit; values are read as mM/s');
  end
else
  warning('No fluxes found in file');
end

dmu = [];
keq = [];

if nargout > 3
  if find(strcmp('ReactionGibbsFreeEnergy',sbtab_document_get_table_names(sbtab)))
    dmu_table = sbtab_document_get_table(sbtab,'ReactionGibbsFreeEnergy');
    sbtab_dmu = sbtab_to_struct(dmu_table,'column');
    ll = label_names(network.actions,sbtab_dmu.Reaction);
    dmu = nan(length(network.actions),1);
    dmu(ll~=0) = cell_string2num(sbtab_dmu.Value(ll(ll~=0)));
    % energy unit: table attribute Unit or column Unit; values are converted to kJ/mol
    dmu_attributes = sbtab_table_get_attributes(dmu_table);
    dmu_unit = '';
    if isfield(dmu_attributes,'Unit'),
      dmu_unit = dmu_attributes.Unit;
    elseif isfield(sbtab_dmu,'Unit')
      col_units = setdiff(unique(sbtab_dmu.Unit(ll(ll~=0))), {''});
      if length(col_units) > 1, error('Different energy units in table ReactionGibbsFreeEnergy: %s', strjoin(column(col_units)', ', ')); end
      if length(col_units), dmu_unit = col_units{1}; end
    end
    units.dmu = dmu_unit;
    if ~isempty(dmu_unit)
      dmu = energy_unit_in_kJ_per_mol(dmu_unit, 'table ReactionGibbsFreeEnergy') * dmu;
    else
      warning('The table ReactionGibbsFreeEnergy declares no unit; values are read as kJ/mol');
    end
  else
    warning('No Reaction Gibbs free energy values found in file');
  end
end

if nargout > 4
  if find(strcmp('EquilibriumConstant',sbtab_document_get_table_names(sbtab)))
    keq_table = sbtab_document_get_table(sbtab,'EquilibriumConstant');
    sbtab_keq = sbtab_to_struct(keq_table,'column');
    ll = label_names(network.actions,sbtab_keq.Reaction);
    keq = nan(length(network.actions),1);
    keq(ll~=0) = cell_string2num(sbtab_keq.Value(ll(ll~=0)));
    keq_attributes = sbtab_table_get_attributes(keq_table);
    if ~isfield(keq_attributes,'StandardConcentration')
      error('The table EquilibriumConstant does not declare a standard concentration. Please add the table attribute StandardConcentration=''1M'' or ''1mM'' to its !!SBtab line.');
    end
    units.keq_standard_concentration = keq_attributes.StandardConcentration;
    keq = standard_concentration_convert(keq, 'Keq', network, keq_attributes.StandardConcentration, '1 mM');
  else
    warning('No equilibrium constant values found in file');
  end
end

theta = [];
if nargout > 5 && ~isempty(keq)
  theta = log(keq) - network.N' * log(c);
end
