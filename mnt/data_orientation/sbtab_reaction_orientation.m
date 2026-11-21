function [orientation, ind_reaction, method] = sbtab_reaction_orientation(network, data_table, options)

% [orientation, ind_reaction, method] = sbtab_reaction_orientation(network, data_table, options)
%
% Determine, for each row of an SBtab data table, whether the reaction is oriented in the same
% way as in the model, or in the opposite way.
%
% Inputs
%   network      network structure (fields actions, metabolites, N; optional: reaction_KEGGID,
%                reaction_BIGGID, metabolite_KEGGID, reaction_KEGG_orientation,
%                reaction_BIGG_orientation (orientation of the model reactions relative to the KEGG
%                or BiGG reactions: +1, -1, NaN; set by sbtab_to_network from columns
%                !ReactionIdentifiers:kegg.reaction or !ReactionIdentifiers:bigg.reaction))
%   data_table   SBtab table object with a column !Reaction (or reaction identifier columns)
%   options      struct with (optional) fields
%     .match_data_by      'ModelElementId' (default), 'KeggId', or 'BiggId': how table rows are
%                         matched to model reactions (as in sbtab_load_network_model_and_data)
%     .model_orientation  name of the reaction orientation of the model (e.g.
%                         'Model:escherichia-coli-ccm-noor-2016'); compared with the table
%                         attribute ReactionOrientation
%     .model_database_orientation  orientation of the model reactions relative to the database
%                         reactions, for models without the fields reaction_KEGG_orientation and
%                         reaction_BIGG_orientation: 'unknown' (default) or 'orientation-equal'
%                         (all model reactions are oriented as in the databases)
%
% Outputs (one entry per table row)
%   orientation   +1 (same orientation as in the model), -1 (opposite orientation), or NaN (unknown,
%                 or the row does not refer to a model reaction)
%   ind_reaction  index of the model reaction (NaN if the row does not match a model reaction)
%   method        how the orientation was determined: 'formula-kegg', 'formula', 'identifier-kegg',
%                 'identifier-bigg', 'table-attribute', or '' (unknown)
%
% The orientation of a row is determined (in this order of priority) from
%   1. the column !ReactionFormula:Identifiers:kegg.compound (reaction formula with KEGG compound
%      IDs), compared with the model reaction via network.metabolite_KEGGID
%   2. the column !ReactionFormula (reaction formula with the compound IDs of the model)
%   3. the reaction orientations in the columns !Reaction:Identifiers:kegg.reaction and
%      !Reaction:Identifiers:bigg.reaction (or !ReactionIdentifiers:..., in Reaction tables),
%      (plain IDs: orientation-equal; e.g. ["R01068","orientation-reversed"]), combined with the orientation of the model
%      reaction relative to the same database reaction. The database IDs in the table and in the
%      model must agree. KEGG: the orientation of the model reaction is computed by
%      mnt_reaction_kegg_orientation from the reaction formula and the KEGG equation (stated
%      orientations, network.reaction_KEGG_orientation or options.model_database_orientation, are
%      used only if the formula does not decide); BiGG: network.reaction_BIGG_orientation, or
%      options.model_database_orientation. Not used for SBtab 1.0 tables (table attribute
%      SBtabVersion), in which plain IDs do not state an orientation.
%   4. the table attribute ReactionOrientation: if it equals options.model_orientation, all rows
%      have the orientation of the model
% Formulas are compared by the compounds that occur in both formulas (H+ and H2O are ignored):
% compounds on the same side vote for the same orientation, compounds on opposite sides vote
% for the opposite orientation.

eval(default('options','struct'));
options_default = struct('match_data_by', 'ModelElementId', 'model_orientation', [], ...
                         'model_database_orientation', 'unknown');
options = join_struct(options_default, options);

n_rows = sbtab_table_n_rows(data_table);
orientation  = nan(n_rows,1);
ind_reaction = nan(n_rows,1);
method       = repmat({''}, n_rows, 1);

% -------------------------------------
% match rows to model reactions

switch options.match_data_by
  case 'ModelElementId',
    data_ids  = get_column(data_table, 'Reaction');
    model_ids = network.actions;
  case 'KeggId',
    data_ids  = identifier_column(data_table, 'kegg.reaction');
    model_ids = model_database_ids(network, 'reaction_KEGGID');
  case 'BiggId',
    data_ids  = identifier_column(data_table, 'bigg.reaction');
    model_ids = model_database_ids(network, 'reaction_BIGGID');
  otherwise,
    error('Unknown option match_data_by: %s', options.match_data_by);
end

if isempty(data_ids), return; end
if ~strcmp(options.match_data_by, 'ModelElementId')
  data_ids = sbtab_reaction_identifiers_parse(data_ids);   % IDs (also from JSON strings ["R01068","orientation-reversed"])
end

% a database ID may match several model reactions (e.g. isoenzymes, compartments): ind_reaction is
% the first of them; the orientation is used only if it is the same for all of them
matches = cell(n_rows, 1);
for it = 1:n_rows
  if ~isempty(data_ids{it})
    ll = find(strcmp(data_ids{it}, model_ids));
    if length(ll) == 1 || (length(ll) > 1 && ~strcmp(options.match_data_by, 'ModelElementId'))
      ind_reaction(it) = ll(1);
      matches{it} = column(ll)';
    end
  end
end

% -------------------------------------
% orientation from formulas or from the table attribute

formula_kegg = get_column(data_table, 'ReactionFormula:Identifiers:kegg.compound');
formula      = get_column(data_table, 'ReactionFormula');

table_orientation = '';
if isfield(data_table.attributes, 'ReactionOrientation')
  table_orientation = data_table.attributes.ReactionOrientation;
end

% orientations relative to database reactions (data table and model)
databases = {'kegg', 'KEGG'; 'bigg', 'BIGG'};
identifier_orientation = struct;
% SBtab 1.0 tables: plain database IDs do not state an orientation (step 3 is skipped)
table_version = nan;
if isfield(data_table.attributes, 'SBtabVersion')
  table_version = str2double(num2str(data_table.attributes.SBtabVersion));
end
if isfinite(table_version) && table_version < 1.1, databases = cell(0,2); end
for d = 1:size(databases,1)
  db = databases{d,1};
  entries = identifier_column(data_table, [db '.reaction']);
  model_id_field = ['reaction_' databases{d,2} 'ID'];
  if isempty(entries) || ~isfield(network, model_id_field), continue; end
  [ids, ~, ~, data_sign] = sbtab_reaction_identifiers_parse(entries);
  model_field = ['reaction_' databases{d,2} '_orientation'];
  stated = isfield(network, model_field) || strcmp(options.model_database_orientation, 'orientation-equal');
  if strcmp(db, 'kegg')
    % orientation of the model reactions relative to the KEGG reactions: from the reaction formulas
    % (compared with the KEGG equations), otherwise from the stated orientations (plain IDs:
    % orientation-equal) if they are given (see mnt_reaction_kegg_orientation)
    model_sign = mnt_reaction_kegg_orientation(network, struct('use_annotation', stated));
    if all(isnan(model_sign)), continue; end
  elseif isfield(network, model_field)
    model_sign = column(network.(model_field));
  elseif stated
    model_sign = ones(length(network.actions), 1);
  else
    continue
  end
  identifier_orientation.(db) = struct('ids', {ids}, 'data_sign', data_sign, ...
                                       'model_ids', {model_database_ids(network, model_id_field)}, 'model_sign', model_sign);
end

has_kegg = isfield(network, 'metabolite_KEGGID');
ignore_kegg = {'C00080', 'C00001', 'C18714'}; % H+, H2O
ignore_ids  = {'H2O', 'h2o', 'H', 'h', 'Hplus', 'h2o[c]', 'h2o[e]', 'h[c]', 'h[e]'};

for it = find(isfinite(ind_reaction))'
 row_o = nan(1, length(matches{it})); row_method = repmat({''}, 1, length(matches{it}));
 for jj = 1:length(matches{it})
  j = matches{it}(jj);
  o = nan;
  method{it} = '';
  if has_kegg && ~isempty(formula_kegg) && ~isempty(formula_kegg{it})
    o = compare_formula(formula_kegg{it}, network.N(:,j), network.metabolite_KEGGID, ignore_kegg);
    if isfinite(o), method{it} = 'formula-kegg'; end
  end
  if isnan(o) && ~isempty(formula) && ~isempty(formula{it})
    o = compare_formula(formula{it}, network.N(:,j), network.metabolites, ignore_ids);
    if isfinite(o), method{it} = 'formula'; end
  end
  for db = fieldnames(identifier_orientation)'
    if isfinite(o), break; end
    io = identifier_orientation.(db{1});
    % the database IDs in the table row and in the model must agree
    if ~isempty(io.ids{it}) && strcmp(io.ids{it}, io.model_ids{j}) && isfinite(io.data_sign(it)) && isfinite(io.model_sign(j))
      o = io.data_sign(it) * io.model_sign(j);
      method{it} = ['identifier-' db{1}];
    end
  end
  if isnan(o) && ~isempty(table_orientation) && ~isempty(options.model_orientation) ...
        && strcmp(table_orientation, options.model_orientation)
    o = 1; method{it} = 'table-attribute';
  end
  row_o(jj) = o; row_method{jj} = method{it};
 end
 if all(isfinite(row_o)) && all(row_o == row_o(1))
   orientation(it) = row_o(1); method{it} = row_method{1};
 else
   orientation(it) = nan; method{it} = '';
 end
end


% ------------------------------------------------------------------

function o = compare_formula(formula_string, n_column, model_compound_ids, ignore_ids)

% compare a reaction formula (string) with a column of the stoichiometric matrix
% o = 1 (same orientation), -1 (opposite orientation), nan (no decision)

o = nan;
sides = regexp(formula_string, '<=>|<->|->|=', 'split');
if length(sides) ~= 2, return; end

score = 0;
side_signs = [-1, 1];
for is = 1:2
  terms = strtrim(strsplit(sides{is}, ' + '));
  for t = 1:length(terms)
    term = strtrim(terms{t});
    if isempty(term), continue; end
    parts = strsplit(term, ' ');
    compound = parts{end};
    if sum(strcmp(compound, ignore_ids)), continue; end
    ll = find(strcmp(compound, model_compound_ids));
    if isempty(ll), continue; end
    model_stoich = sum(n_column(ll));
    if model_stoich ~= 0
      score = score + side_signs(is) * sign(model_stoich);
    end
  end
end

if score > 0, o = 1; elseif score < 0, o = -1; end


% ------------------------------------------------------------------

function ids = model_database_ids(network, field)

% database IDs of the model reactions (JSON strings ["R01068","orientation-reversed"] -> IDs)
ids = column(network.(field));
ids(~cellfun(@ischar, ids)) = {''};
ids = column(sbtab_reaction_identifiers_parse(ids));


% ------------------------------------------------------------------

function c = identifier_column(data_table, data_collection)

% column !Reaction:Identifiers:<data_collection> (Quantity tables) or
% !ReactionIdentifiers:<data_collection> (Reaction tables)
c = get_column(data_table, ['Reaction:Identifiers:' data_collection]);
if isempty(c), c = get_column(data_table, ['ReactionIdentifiers:' data_collection]); end


% ------------------------------------------------------------------

function c = get_column(data_table, column_name)

c = sbtab_table_get_column(data_table, column_name, 0, 0);
if ~isempty(c), c = column(c); end
