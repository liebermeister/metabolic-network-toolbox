function [data_table, report] = kinetic_data_orient_by_kegg_ids(network, data_table, data_file, verbose)

% KINETIC_DATA_ORIENT_BY_KEGG_IDS Convert a kinetic data table to the reaction orientation of a model (KEGG IDs)
%
% [data_table, report] = kinetic_data_orient_by_kegg_ids(network, data_table, data_file, verbose)
%
% Used by kinetic_data_load for data that are matched to the model by KEGG reaction IDs. The rows
% of the SBtab table data_table are matched to the model reactions by their KEGG reaction IDs
% (column !Reaction:Identifiers:kegg.reaction). A row is converted (sbtab_orient_data_table) if
% its orientation differs from the orientation of the model reaction:
%   data orientation:  stated in the reaction identifier (R01015: orientation of the KEGG reaction;
%                      ["R01015","orientation-reversed"]: the reverse reaction), unless the row has a
%                      reaction formula with KEGG compound IDs (!ReactionFormula:Identifiers:kegg.compound)
%   model orientation: computed from the reaction formula and the KEGG equation
%                      (mnt_reaction_kegg_orientation); if the formula does not decide, the stated
%                      orientation of the model annotation (plain IDs: orientation-equal)
% Forward and reverse catalytic rate constants are exchanged, equilibrium constants inverted, Gibbs
% free energies of reaction change their sign, etc. (quantity_orientation_dependence.tsv).
%
% Rows whose column !Reaction names a model reaction, but whose KEGG annotation states another
% orientation than the model reaction has, are converted as well (the annotation decides), with a
% warning (correct for database values given in the KEGG orientation, e.g. the NIST equilibrium
% constants in the parameter balancing examples; wrong if the values refer to the model reaction).
% SBtab 1.0 tables are not converted (plain KEGG IDs do not state an orientation in SBtab 1.0).
%
% Inputs
%   network     network structure (fields reaction_KEGGID or Identifiers_kegg_reaction,
%               metabolite_KEGGID or Identifiers_kegg_compound, N, actions)
%   data_table  SBtab table object
%   data_file   file name (for messages only)
%   verbose     (default 0)
%
% Outputs
%   data_table  converted table (unchanged if it has no KEGG reaction IDs, or the network has none)
%   report      see sbtab_orient_data_table ([] if nothing was done)
%
% See also kinetic_data_load, mnt_reaction_kegg_orientation, sbtab_orient_data_table

if ~exist('data_file', 'var') || ~ischar(data_file), data_file = ''; end
if ~exist('verbose', 'var'), verbose = 0; end
report = [];

if ~sbtab_table_has_column(data_table, 'Reaction:Identifiers:kegg.reaction'), return; end

% SBtab 1.0 tables: plain KEGG IDs do not state an orientation (the values refer to the reactions
% as used in the file, usually the model reactions): no conversion
if isfield(data_table.attributes, 'SBtabVersion')
  table_version = str2double(num2str(data_table.attributes.SBtabVersion));
  if isfinite(table_version) && table_version < 1.1
    if verbose
      display(sprintf('  kinetic_data_load: data file %s is SBtab %s: reaction orientations are not converted', ...
                      data_file, num2str(data_table.attributes.SBtabVersion)));
    end
    return
  end
end

% network fields used by the orientation functions
if ~isfield(network, 'reaction_KEGGID') && isfield(network, 'Identifiers_kegg_reaction')
  network.reaction_KEGGID = network.Identifiers_kegg_reaction;
end
if ~isfield(network, 'metabolite_KEGGID') && isfield(network, 'Identifiers_kegg_compound')
  network.metabolite_KEGGID = network.Identifiers_kegg_compound;
end
if ~isfield(network, 'reaction_KEGGID') || ~isfield(network, 'N'), return; end
if ~isfield(network, 'actions'), network.actions = cellstr(num2str((1:size(network.N,2))')); end

% the table rows must have a quantity type (column !QuantityType or table attribute)
[data_table, report] = sbtab_orient_data_table(network, data_table, ...
    struct('match_data_by', 'KeggId', 'model_database_orientation', 'orientation-equal', 'verbose', verbose));

if isempty(report.reversed_reactions), return; end

% rows that name a model reaction in column !Reaction, but were converted
reaction_entries = report.reversed_reactions;
reaction_entries = reaction_entries(cellfun(@ischar, reaction_entries));
suspicious = unique(intersect(reaction_entries, network.actions));
if ~isempty(suspicious)
  warning(sprintf(['kinetic_data_load: data file %s: rows for the model reactions %s were converted to the model ' ...
                   'orientation because their KEGG annotation (!Reaction:Identifiers:kegg.reaction) states the other ' ...
                   'orientation. This is correct for database values given in the orientation of the KEGG reaction; ' ...
                   'if the values refer to the model reactions, the annotation should be ["R..","orientation-reversed"] ' ...
                   '(check with modeling-toolkit annotate --mode orientations)'], data_file, strjoin(column(suspicious)', ', ')));
end

if verbose
  display(sprintf('  kinetic_data_load: %d data items converted to the reaction orientation of the model (file %s)', ...
                  length(report.reversed_reactions), data_file));
end
