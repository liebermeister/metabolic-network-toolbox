function [kinetics, sbtab_table, other_parameters] = sbtab_to_modular_rate_law(network, file_kinetic_data, options)

% [kinetics, sbtab_table, other_parameters] = sbtab_to_modular_rate_law(network,file_kinetic_data,options)
%
% Build 'kinetics' data structure from kinetic data (in SBtab file)
%
% Please note:
%   The standard concentration of the Keq values is read from the table attribute StandardConcentration
%   ('1M' or '1mM'); a table with equilibrium constants that does not declare it is rejected with an
%   error. The values are converted to 1 mM, the standard
%   concentration used in 'kinetics'.
%
% Units: values are converted to mM (KM, KA, KI, concentrations), 1/s (kcat, KV) and Da (molecular masses)
%   from the units in the column Unit; unknown units give an error; missing units: these units are assumed,
%   with a warning (since 2026-11-28; before, the column Unit was ignored)
%
% Similar functions: 'ms_import_kinetic'

eval(default('options','struct'));

options_default = struct('use_sbml_ids',1,'kinetic_law','cs','verbose','0');
options         = join_struct(options_default,options);

switch options.kinetic_law
  case {'cs','ms','rp','ma','fm'}  % UPDATE rate law names!
    kinetics = set_kinetics(network,options.kinetic_law);
  otherwise, error('Conversion is only possible for modular rate laws');
end

if ischar(file_kinetic_data)
  sbtab_table = sbtab_table_load(file_kinetic_data);
else
  %% assume that file_kinetic_data contains already an sbtab data structure
  sbtab_table = file_kinetic_data;
end

table_attributes = sbtab_table_get_attributes(sbtab_table);
sbtab_table_check_linear_scale(sbtab_table, 'table of kinetic constants');
if isfield(table_attributes,'StandardConcentration')
  standard_concentration = table_attributes.StandardConcentration;
else
  standard_concentration = '';
end

QuantityType = sbtab_table_get_column(sbtab_table,'QuantityType');
if sbtab_table_has_column(sbtab_table,'Value')
  Value        = cell_string2num(sbtab_table_get_column(sbtab_table,'Value'));
else
  Value        = cell_string2num(sbtab_table_get_column(sbtab_table,'Mode'));
end
% units (column Unit): values are converted to the units used in 'kinetics' (mM, 1/s, Da);
% unknown units give an error; if the column Unit is missing (or a cell is empty), these units are assumed
% (with a warning)
if sbtab_table_has_column(sbtab_table,'Unit')
  Unit = sbtab_table_get_column(sbtab_table,'Unit');
else
  Unit = repmat({''}, size(QuantityType));
end
Value = column(Value);
missing_unit = {};
for it = 1:length(QuantityType)
  context = sprintf('kinetic constants, %s', QuantityType{it});
  switch QuantityType{it}
    case {'Michaelis constant','inhibitory constant','activation constant','concentration','concentration of enzyme'}
      if isempty(Unit{it}), missing_unit{end+1} = QuantityType{it};
      else, Value(it) = concentration_unit_in_mM(Unit{it}, context) * Value(it); end
    case {'catalytic rate constant geometric mean','substrate catalytic rate constant','product catalytic rate constant'}
      if isempty(Unit{it}), missing_unit{end+1} = QuantityType{it};
      else, Value(it) = rate_constant_unit_in_per_s(Unit{it}, context) * Value(it); end
    case {'molecular mass','protein molecular mass'}
      if isempty(Unit{it}), missing_unit{end+1} = QuantityType{it};
      else, Value(it) = mass_unit_in_Da(Unit{it}, context) * Value(it); end
  end
end
if length(missing_unit)
  warning('Kinetic constants without unit (%s); assuming mM, 1/s, Da', strjoin(unique(missing_unit), ', '));
end

Compound     = sbtab_table_get_column(sbtab_table,'Compound');
Reaction     = sbtab_table_get_column(sbtab_table,'Reaction');
% IDs written with an SBML-style prefix ('3pg_c' -> '_3pg_c', older versions of modular_rate_law_to_sbtab):
% map them back to the network IDs
Compound = restore_prefixed_ids(Compound, network.metabolites);
Reaction = restore_prefixed_ids(Reaction, network.actions);
compound_ind = label_names(Compound,network.metabolites);
reaction_ind = label_names(Reaction,network.actions);
sdm = setdiff(network.metabolites,Compound);
sdr = setdiff(network.actions,Reaction);
if length(sdm)+length(sdr)
  sdm
  sdr
  error('Information about metabolites and / or reactions missing in data file');
end
[nr,nm,nx,ind_KM,ind_KA,ind_KI,nKM,nKA,nKI] = network_numbers(network);

ind_Keq = find(strcmp(QuantityType,'equilibrium constant'));
ind_Keq = ind_Keq(label_names(Reaction(ind_Keq),network.actions));
kinetics.Keq = Value(ind_Keq);

if length(ind_Keq)
  if isempty(standard_concentration)
    error('The table of kinetic constants contains equilibrium constants, but does not declare a standard concentration. Please add the table attribute StandardConcentration=''1M'' or ''1mM'' to its !!SBtab line.');
  end
  % convert equilibrium constants from the standard concentration of the file to 1 mM
  if standard_concentration_in_mM(standard_concentration) ~= 1
    kinetics.Keq = standard_concentration_convert(kinetics.Keq, 'Keq', network, standard_concentration, '1 mM');
    display(sprintf('Converting equilibrium constants from standard concentration %s to 1 mM.', standard_concentration));
  end
end

ind_KV = find(strcmp(QuantityType,'catalytic rate constant geometric mean'));
ind_KV = ind_KV(label_names(Reaction(ind_KV),network.actions));
kinetics.KV = Value(ind_KV);

ind_Kcatf = find(strcmp(QuantityType,'substrate catalytic rate constant'));
ind_Kcatf = ind_Kcatf(label_names(Reaction(ind_Kcatf),network.actions));
kinetics.Kcatf = Value(ind_Kcatf);

ind_Kcatr = find(strcmp(QuantityType,'product catalytic rate constant'));
ind_Kcatr = ind_Kcatr(label_names(Reaction(ind_Kcatr),network.actions));
kinetics.Kcatr = Value(ind_Kcatr);

ind_KM  = find(strcmp(QuantityType,'Michaelis constant'));
ind_KMc = label_names(Compound(ind_KM),network.metabolites);
ind_KMr = label_names(Reaction(ind_KM),network.actions);
kinetics.KM = zeros(nr,nm);
kinetics.KM(sub2ind([nr,nm],ind_KMr,ind_KMc)) = Value(ind_KM);

ind_KI  = find(strcmp(QuantityType,'inhibitory constant'));
ind_KIc = label_names(Compound(ind_KI),network.metabolites);
ind_KIr = label_names(Reaction(ind_KI),network.actions);
kinetics.KI = zeros(nr,nm);
kinetics.KI(sub2ind([nr,nm],ind_KIr,ind_KIc)) = Value(ind_KI);

ind_KA  = find(strcmp(QuantityType,'activation constant'));
ind_KAc = label_names(Compound(ind_KA),network.metabolites);
ind_KAr = label_names(Reaction(ind_KA),network.actions);
kinetics.KA = zeros(nr,nm);
kinetics.KA(sub2ind([nr,nm],ind_KAr,ind_KAc)) = Value(ind_KA);

ind_c = find(strcmp(QuantityType,'concentration'));
ll    = label_names(Compound(ind_c),network.metabolites);
ind_c = ind_c(find(ll));
kinetics.c = Value(ind_c);

ind_u = find(strcmp(QuantityType,'concentration of enzyme'));
ll    = label_names(Reaction(ind_u),network.actions);
ind_u = ind_u(find(ll));
kinetics.u = Value(ind_u);

ind_CompoundMass = find(strcmp(QuantityType,'molecular mass'));
ll = label_names(network.metabolites,Compound(ind_CompoundMass));
other_parameters.metabolite_mass     = nan * ones(nm,1);
other_parameters.metabolite_mass(find(ll)) = Value(ind_CompoundMass(ll(find(ll))));

ind_EnzymeMass = find(strcmp(QuantityType,'protein molecular mass'));
ll = label_names(network.actions,Reaction(ind_EnzymeMass));
other_parameters.enzyme_mass   = nan * ones(nr,1);
other_parameters.enzyme_mass(find(ll))     = Value(ind_EnzymeMass(ll(find(ll))));

if isempty(kinetics.Keq)
  error('No Keq values found');
end

% -----------------------
% Double check consistency between kinetic constants

modular_rate_law_haldane(network,kinetics);
modular_rate_law_haldane_kcat(network,kinetics);


% -------------------------------------------------------------------

function ids = restore_prefixed_ids(ids, known)
% '_3pg_c' -> '3pg_c' if the prefixed ID is unknown and the ID without the prefix is known
ids = cellstr(ids);
candidates = regexprep(ids, '^_(?=\d)', '');
fix = ~ismember(ids, known) & ismember(candidates, known);
ids(fix) = candidates(fix);
