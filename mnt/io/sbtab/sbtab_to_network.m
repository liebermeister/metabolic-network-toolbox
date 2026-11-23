function [network, kinetic_data] = sbtab_to_network(filename,options)

% SBTAB_TO_NETWORK Read a network structure and kinetic data from SBtab
%
% [network, parameter_table] = sbtab_to_network(filename,options)
%
% Read network structure and kinetic data from SBtab files
% (for the opposite conversion, use 'network_to_sbtab');
%
% The second output contains the SBtab table with kinetic parameters
% (empty if no parameters were read).
%
%Insert kinetic parameters that *directly* appear in the rate law specified in "options.kinetic_law"
%
% Assumes three input files:
%  [filename]_Reaction.tsv
%  [filename]_Compound.tsv
%  [filename]_QuantityData.tsv
%
% The last one can be omitted if options.load_quantity_table = 0;
% or another file name can be explicitly given in options.quantity_table_file
% also see network_to_sbtab.m
%
% Further optional input tables:
%  [filename]_Regulation.tsv  (table type Regulation; in an SBtab document: TableID 'Regulation')
%  [filename]_Regulator.tsv   (table type Regulator, regulators of gene expression with column
%                              ActivityCondition; in an SBtab document: TableID 'Regulator';
%                              see sbtab_regulator_table_to_network)
%  [filename]_Position.tsv (or [filename]_Layout.tsv)
%
% Biomass reactions: the optional attribute BiomassReactionID of the Reaction table (a comma-separated
% list of reaction IDs, e.g. BiomassReactionID='Biomass_Ecoli_core_w_GAM') is read into the field
% network.biomass_reactions (cell array of strings; empty if the attribute is missing)
%
% Non-enzymatic reactions: the optional Boolean column !IsNonEnzymatic of the Reaction table (SBtab
% standard column) declares reactions that the model treats as not catalysed by an enzyme (diffusion,
% spontaneous reactions, pseudo or lumped reactions such as ATP maintenance): no enzyme, no enzyme cost.
% It is read into network.reaction_is_non_enzymatic (logical; see network_non_enzymatic_reactions).
% Biomass reactions are declared only by BiomassReactionID; if flagged, they are unflagged with a warning.
%
% OR: instead of a filename, an SBtab data structure can given directly!!
%
% OR: if options.one_sbtab_file = 1 has been set, all data are read from one SBtab file (several tables)
%
% Options and their default values:
%
%  options_default.verbose             = 0;     % verbose mode
%  options_default.kinetic_law         = 'cs';  % type of modular rate law to be used
%  options_default.use_compound_table  = 1;     % use input file for compounds?
%  options_default.load_quantity_table = 1;     % use input file for parameter data?
%  options_default.quantity_table_file = '';    % filename for parameter data
%  options_default.use_sbml_ids        = 0;     % use sbml_ids from input files
%  options_default.extension           ='.tsv'; % default extension of input files
%  options_default.read_positions      = 1;     % expect SBtab table to contain position information
%  options_default.position_file       = [];    % filename for position information (overrides the default file name)
%  options_default.only_reaction_table = 0;     % read only reaction table (no compounds and parameters)
%                                               % assume full filename to be given
%  options_default.one_sbtab_file      = 1;     % all data from one SBtab file (several tables)
%
% See also: network_to_sbtab, network_sbml_import

try
  sbtab_version;
catch err
  error('The SBtab toolbox for matlab must be installed');
end

%network_sbtab_check_for_errors(my_sbtab);

eval(default('options','struct'));

options_default.verbose             = 0;     % verbose mode
options_default.kinetic_law         = 'cs';  % type of modular rate law to be used
options_default.use_compound_table  = 1;     % use input file for compounds?
options_default.load_quantity_table = 1;     % use input file for parameter data?
options_default.quantity_table_file = '';    % filename for parameter data
options_default.use_sbml_ids        = 0;     % use sbml_ids from input files
options_default.extension           ='.tsv'; % default extension of input files
options_default.read_positions      = 1;     % expect SBtab table to contain position information
options_default.position_file       = [];    % filename for position information
options_default.omit_water          = 1;     % set row for water in stoich matrix to zero
options_default.only_reaction_table = 0;     % read only reaction table (no compounds and parameters)
% assume full filename to be given
options_default.one_sbtab_file      = 1;     % all data from one SBtab file (several tables)

options = join_struct(options_default,options);

kinetic_data = [];

if options.only_reaction_table
  options.use_compound_table = 0;
  options.load_quantity_table = 0;
end

% sbtab_table_print(filename.tables.Parameter,'all')

if options.one_sbtab_file
  filename = sbtab_document_load_from_one(filename);
  if ~isfield(filename.tables,'Parameter'), options.load_quantity_table = 0; end
end

if ~length(options.position_file)
  if ~ischar(filename)
    if ~isfield(filename.tables,'Position')
      options.read_positions = 0;
    end
  end
end

if ischar(filename)
  if options.only_reaction_table
    filename_reactions = filename;
    filename_compounds = [];
    filename_regulation = [];
    filename_regulator = [];
    filename_position  = [];
  else
    % Assume that "filename" is an actual filename
    filename_reactions = [filename '_Reaction' options.extension];
    filename_compounds = [filename '_Compound' options.extension];
    filename_regulation = [filename '_Regulation' options.extension];
    if exist(filename_regulation,'file')
      filename_regulation = sbtab_table_load(filename_regulation);
    else
      filename_regulation = [];
    end
    filename_regulator = [filename '_Regulator' options.extension];
    if ~exist(filename_regulator,'file')
      filename_regulator = [];
    end
    if options.read_positions
      % layout table: file [filename]_Position or (newer name) [filename]_Layout
      filename_position = [filename '_Position' options.extension];
      if ~exist(filename_position,'file')
        filename_position = [filename '_Layout' options.extension];
      end
      if ~exist(filename_position,'file')
        filename_position = [];
      end
    else
      filename_position = [];
    end
  end
else
  % Assume that "filename" is an SBtab data structure!
  % Tables are found by their TableType (TableIDs may differ, e.g. 'reaction' in files written by
  % the Python converter sbml2sbtab); if several tables have the type, the one with the usual
  % TableID is used. Files without a table of the type: tables with the usual TableIDs
  filename_reactions  = sbtab_table_of_type(filename, 'Reaction',   {'Reaction'});
  if isempty(filename_reactions)
    error('The SBtab document contains no table of TableType ''Reaction''');
  end
  filename_compounds  = sbtab_table_of_type(filename, 'Compound',   {'Compound'});
  % Regulation table (kinetic regulation of enzymes; older files: TableID 'EnzymeRegulation')
  filename_regulation = sbtab_table_of_type(filename, 'Regulation', {'Regulation', 'EnzymeRegulation'});
  % Regulator table (regulators of gene expression)
  filename_regulator  = sbtab_table_of_type(filename, 'Regulator',  {'Regulator'});
  % Layout table
  filename_position   = sbtab_table_of_type(filename, 'Position',   {'Position', 'Layout'});
  % Compartment table (optional; columns ID, Size)
  filename_compartment = sbtab_table_of_type(filename, 'Compartment', {'Compartment'});
  % Pool table (optional; pooled compounds, columns ID, Members, Weighting; since 2026-11-22)
  filename_pool = sbtab_table_of_type(filename, 'Pool', {'Pool'});
end

% a layout file given in options.position_file has priority
if length(options.position_file)
  filename_position = options.position_file;
end

% If thermodynamic parameters are in an extra table, copy them into table "Parameters"

if isstruct(filename) && isfield(filename.tables,'Thermodynamics')
  if isfield(filename.tables,'Parameter')
    filename.tables.Parameter = sbtab_table_combine_vertically(filename.tables.Thermodynamics,filename.tables.Parameter);
  end
end

if options.use_compound_table ==0
  filename_compounds = [];
end

network = network_build_from_sum_formulae(filename_reactions, filename_compounds, [], filename_regulation);

if length(filename_regulator)
  network = sbtab_regulator_table_to_network(network, filename_regulator);
end

network.biomass_reactions = sbtab_reaction_list_attribute(network, filename_reactions, 'BiomassReactionID', 'biomass');
is_non_enzymatic = sbtab_reaction_boolean_column(network, filename_reactions, 'IsNonEnzymatic');
if ~isempty(is_non_enzymatic)
  is_biomass = ismember(network.actions(:), network.biomass_reactions);
  if any(is_non_enzymatic & is_biomass)
    warning('sbtab_to_network: biomass reaction(s) %s not treated as non-enzymatic (column IsNonEnzymatic; biomass reactions are declared by BiomassReactionID only)', strjoin(network.actions(is_non_enzymatic & is_biomass), ', '));
    is_non_enzymatic = is_non_enzymatic & ~is_biomass;
  end
  network.reaction_is_non_enzymatic = is_non_enzymatic;
end

% compartments (since 2026-11-17): Compound!Location (read by network_build_from_sum_formulae) and table Compartment
if exist('filename_compartment','var') && ~isempty(filename_compartment)
  network = sbtab_compartments_to_network(network, filename_compartment);
elseif isfield(network, 'metabolite_compartments')
  locations = network.metabolite_compartments(~cellfun(@isempty, network.metabolite_compartments));
  network.compartments      = unique(locations, 'stable');
  network.compartment_sizes = ones(length(network.compartments),1);
end

% reference volume of fluxes and enzyme amounts (document attribute ReferenceVolume; since 2026-11-22)
if isstruct(filename) && isfield(filename, 'attributes') && isfield(filename.attributes, 'ReferenceVolume')
  network.reference_volume = filename.attributes.ReferenceVolume;
end

% pooled compounds (table Pool; since 2026-11-22)
if exist('filename_pool','var') && ~isempty(filename_pool)
  network = sbtab_pools_to_network(network, filename_pool);
end

if isfield(network,'IsReversible')
  network.reversible(find(strcmpi('True',network.IsReversible))) = 1;
  network.reversible(find(strcmpi('False',network.IsReversible))) = 0;
end

if isfield(network,'IsConstant')
  network.external(find(strcmpi('True',network.IsConstant))) = 1;
end

if options.omit_water
  if network_find_water(network)
    if options.verbose
      display('  WARNING (sbtab_to_network.m): Water as a chemical species causes problems in thermodynamic and kinetic models; setting stoichiometric coefficients for water to zero');
    end
    network.N(network_find_water(network),:) = 0;
  end
end


% -------------------------------------------
% Layout (optional)

if length(filename_position)
  network = netgraph_read_positions(network, filename_position);
end

% -------------------------------------------
% Parameters (optional)

if options.load_quantity_table

  if length(options.quantity_table_file)
    quantity_table = options.quantity_table_file;
  elseif ischar(filename)
    quantity_table = [filename '_QuantityData' options.extension];
  else
    quantity_table = filename.tables.Parameter;
  end
  [network.kinetics, kinetic_data, other_parameters] = sbtab_to_modular_rate_law(network,quantity_table,options);

  if sum(isfinite(other_parameters.metabolite_mass))
    network.metabolite_mass = other_parameters.metabolite_mass;
  end

  if sum(isfinite(other_parameters.enzyme_mass))
    network.enzyme_mass = other_parameters.enzyme_mass;
  end

end


% -------------------------------------------------------------------

function network = sbtab_compartments_to_network(network, compartment_table)

% Compartments and their sizes from an SBtab table of type Compartment (columns ID, Size)
% Optional columns (since 2026-11-22; SBtab 1.1/1.2 compartment extension):
%   Unit               -> network.compartment_size_unit (sizes are relative to the reference volume if
%                         Unit is empty or 'dimensionless'; network.compartment_sizes holds the values as given)
%   pH, IonicStrength, pMg, ElectricPotential (mV)
%                      -> network.compartment_pH, compartment_ionic_strength, compartment_pMg,
%                         compartment_electric_potential (NaN where missing)

ids   = column(sbtab_table_get_column(compartment_table, 'ID'));
sizes = ones(length(ids),1);
if sbtab_table_has_column(compartment_table, 'Size')
  sizes = column(sbtab_table_get_column(compartment_table, 'Size', 1));
end
network.compartments      = ids;
network.compartment_sizes = sizes;
if sbtab_table_has_column(compartment_table, 'Unit')
  network.compartment_size_unit = column(sbtab_table_get_column(compartment_table, 'Unit'));
end
optional_columns = {'pH', 'compartment_pH'; 'IonicStrength', 'compartment_ionic_strength'; ...
                    'pMg', 'compartment_pMg'; 'ElectricPotential', 'compartment_electric_potential'};
for it = 1:size(optional_columns, 1)
  if sbtab_table_has_column(compartment_table, optional_columns{it,1})
    network.(optional_columns{it,2}) = column(sbtab_table_get_column(compartment_table, optional_columns{it,1}, 1));
  end
end
if isfield(network, 'metabolite_compartments')
  unknown = setdiff(network.metabolite_compartments(~cellfun(@isempty, network.metabolite_compartments)), ids);
  if ~isempty(unknown)
    warning('sbtab_to_network: compartment(s) %s (column Compound!Location) not in the Compartment table', strjoin(unknown, ', '));
  end
end


% -------------------------------------------------------------------

function network = sbtab_pools_to_network(network, pool_table)

% Pooled compounds from an SBtab table of type Pool (since 2026-11-22):
%   network.metabolite_pools          cell array {pool ID, {member IDs}; ...} (format of the IMF option
%                                     metabolite_pools; members: compound IDs, joined by ' + ' in the table)
%   network.metabolite_pool_weighting cell array of 'amount' (default) or 'concentration'

ids = column(sbtab_table_get_column(pool_table, 'ID'));
members = repmat({''}, length(ids), 1);
if sbtab_table_has_column(pool_table, 'Members')
  members = column(sbtab_table_get_column(pool_table, 'Members'));
end
weighting = repmat({'amount'}, length(ids), 1);
if sbtab_table_has_column(pool_table, 'Weighting')
  weighting = column(sbtab_table_get_column(pool_table, 'Weighting'));
  weighting(cellfun(@isempty, weighting)) = {'amount'};
end
network.metabolite_pools = cell(length(ids), 2);
for it = 1:length(ids)
  network.metabolite_pools{it,1} = ids{it};
  network.metabolite_pools{it,2} = column(strtrim(strsplit(members{it}, '+')));
end
network.metabolite_pool_weighting = weighting;


% -------------------------------------------------------------------

function reactions = sbtab_reaction_list_attribute(network, reaction_table, attribute, label)

% Reaction IDs from a list attribute of the Reaction table, e.g. BiomassReactionID (cell array, {} if missing)

reactions = {};
if ischar(reaction_table)
  if ~exist(reaction_table, 'file'), return; end
  reaction_table = sbtab_table_load(reaction_table);
end
if ~isstruct(reaction_table) || ~isfield(reaction_table, 'attributes') || ~isfield(reaction_table.attributes, attribute)
  return
end
value = strtrim(strsplit(reaction_table.attributes.(attribute), ','));
reactions = value(~cellfun(@isempty, value));
reactions = reactions(:);
unknown = setdiff(reactions, network.actions);
if ~isempty(unknown)
  warning('sbtab_to_network: %s reaction(s) %s (table attribute %s) not found in the network', label, strjoin(unknown, ', '), attribute);
end


% -------------------------------------------------------------------

function values = sbtab_reaction_boolean_column(network, reaction_table, column_name)

% Boolean column of the Reaction table, as a logical vector over network.actions ([] if the column is
% missing). Values True/true/1 -> true; False/false/0/empty -> false. Rows are matched by !ID.

values = [];
if ischar(reaction_table)
  if ~exist(reaction_table, 'file'), return; end
  reaction_table = sbtab_table_load(reaction_table);
end
if ~isstruct(reaction_table) || ~isfield(reaction_table, 'column') || ~ismember(column_name, reaction_table.column.column_names)
  return
end
ids = sbtab_table_get_column(reaction_table, 'ID');
raw = sbtab_table_get_column(reaction_table, column_name);
if isnumeric(raw), raw = cellstr(num2str(raw(:))); end
flag = ismember(lower(strtrim(raw(:))), {'true', '1'});
[found, ind] = ismember(network.actions(:), ids(:));
values = false(length(network.actions), 1);
values(found) = flag(ind(found));


% -------------------------------------------------------------------

function table = sbtab_table_of_type(sbtab_document, table_type, table_ids)

% Table of a given TableType in an SBtab document ([] if there is none). If several tables have
% this type, the first one with one of the TableIDs 'table_ids' (otherwise the first one) is used.
% If no table has this type, the first table with one of the TableIDs is used.

table = [];
ids = fieldnames(sbtab_document.tables);
matching = {};
for it = 1:length(ids)
  my_table = sbtab_document.tables.(ids{it});
  if isfield(my_table,'attributes') && isfield(my_table.attributes,'TableType') && strcmp(my_table.attributes.TableType, table_type)
    matching{end+1} = ids{it};
  end
end
if isempty(matching)
  matching = ids(ismember(ids, table_ids));
  if isempty(matching), return; end
end
preferred = matching(ismember(matching, table_ids));
if length(preferred)
  table = sbtab_document.tables.(preferred{1});
else
  table = sbtab_document.tables.(matching{1});
end
