function [orientation, method, info] = mnt_reaction_kegg_orientation(network, options)

% MNT_REACTION_KEGG_ORIENTATION Orientation of the model reactions relative to their KEGG reactions
%
% [orientation, method, info] = mnt_reaction_kegg_orientation(network, options)
%
% For each reaction of a network with a KEGG reaction ID, determine whether the model reaction is
% written in the same orientation as the KEGG reaction (+1) or in the opposite orientation (-1).
% This is the central function for reaction orientations relative to KEGG: it is used by
% sbtab_reaction_orientation (and therefore by sbtab_orient_data_table, sbtab_orient_data_files
% and kinetic_data_load) and by network_to_sbtab.
%
% The orientation is determined (in this order of priority) from
%   1. the reaction formula: the model reaction (network.N, with the KEGG compound IDs in
%      network.metabolite_KEGGID) is compared with the equation of the KEGG reaction (KEGG
%      equation table, see options.kegg_equation_file). Compounds on the same side vote for
%      orientation-equal, compounds on opposite sides for orientation-reversed (H+ and H2O are
%      ignored). This does not trust the annotation: older model files often contain plain KEGG IDs
%      (which mean orientation-equal in SBtab 1.1 and 1.2) for reactions that are written the other
%      way round.
%   2. the stated orientation of the annotation (network.reaction_KEGG_orientation, set by
%      network_build_from_sum_formulae from columns !ReactionIdentifiers:kegg.reaction with
%      entries like ["R01068","orientation-reversed"]; plain IDs: +1). Without this field, plain
%      KEGG IDs (e.g. from old columns !Identifiers:kegg.reaction) count as orientation-equal (+1).
%
% Inputs
%   network   network structure with fields N, actions, reaction_KEGGID (or
%             Identifiers_kegg_reaction); optional: metabolite_KEGGID (or Identifiers_kegg_compound),
%             reaction_KEGG_orientation
%   options   struct with (optional) fields
%     .kegg_equation_file  file name, or cell array of file names, of SBtab tables with columns
%                          !ID and !Equation (KEGG reaction equations with KEGG compound IDs).
%                          Default: the file kegg_reaction_equations.tsv in the folder of this
%                          function, and the annotation cache of the SBtab toolkit
%                          (~/.cache/modeling-toolkit/annotation-data/kegg_reaction_equations.tsv,
%                          or $MODELING_TOOLKIT_CACHE/annotation-data/...), if it exists
%     .use_formula         (default 1) use the reaction formulas (step 1)
%     .use_annotation      (default 1) use the stated orientations (step 2) if the formula does
%                          not decide
%     .verbose             (default 0) warn about reactions whose stated orientation contradicts
%                          the formula
%
% Outputs (one entry per reaction)
%   orientation  +1 (same orientation as the KEGG reaction), -1 (opposite), NaN (no KEGG ID, or
%                unknown)
%   method       'formula', 'annotation', or '' (unknown)
%   info         struct with fields
%     .kegg_ids               KEGG reaction IDs (without orientation)
%     .formula_orientation    orientation from the formula (+1, -1, NaN)
%     .annotation_orientation stated orientation (+1, -1, NaN)
%     .conflicts              indices of reactions whose stated orientation contradicts the formula
%
% See also sbtab_reaction_orientation, sbtab_orient_data_table, kinetic_data_load, network_to_sbtab

eval(default('options','struct'));
options_default = struct('kegg_equation_file', [], 'use_formula', 1, 'use_annotation', 1, 'verbose', 0);
options = join_struct(options_default, options);

n_reactions = size(network.N, 2);
orientation = nan(n_reactions, 1);
method      = repmat({''}, n_reactions, 1);
info        = struct('kegg_ids', {repmat({''}, n_reactions, 1)}, 'formula_orientation', nan(n_reactions, 1), ...
                     'annotation_orientation', nan(n_reactions, 1), 'conflicts', []);

% KEGG reaction IDs and stated orientations

kegg_entries = [];
if isfield(network, 'reaction_KEGGID'),
  kegg_entries = network.reaction_KEGGID;
elseif isfield(network, 'Identifiers_kegg_reaction'),
  kegg_entries = network.Identifiers_kegg_reaction;
end
if isempty(kegg_entries), return; end
kegg_entries = column(kegg_entries);
kegg_entries(~cellfun(@ischar, kegg_entries)) = {''};
[kegg_ids, ~, ~, stated_sign] = sbtab_reaction_identifiers_parse(kegg_entries);
kegg_ids    = column(kegg_ids);
stated_sign = column(stated_sign);
if isfield(network, 'reaction_KEGG_orientation') && length(network.reaction_KEGG_orientation) == n_reactions
  stated_sign = column(network.reaction_KEGG_orientation);
end
stated_sign(cellfun(@isempty, kegg_ids)) = nan;
info.kegg_ids = kegg_ids;
info.annotation_orientation = stated_sign;

% orientation from the formulas

compound_kegg = {};
if isfield(network, 'metabolite_KEGGID'),
  compound_kegg = column(network.metabolite_KEGGID);
elseif isfield(network, 'Identifiers_kegg_compound'),
  compound_kegg = column(network.Identifiers_kegg_compound);
end

if options.use_formula && ~isempty(compound_kegg)
  compound_kegg(~cellfun(@ischar, compound_kegg)) = {''};
  % entries may contain several IDs (e.g. "C00031 C00267"): use all of them
  compound_kegg_lists = regexp(compound_kegg, 'C\d{5}', 'match');
  equations = kegg_equations(options.kegg_equation_file);
  ignore = {'C00080', 'C00001'};   % H+, H2O
  for j = 1:n_reactions
    if isempty(kegg_ids{j}) || ~isKey(equations, kegg_ids{j}), continue; end
    sides = equations(kegg_ids{j});
    left  = setdiff(sides{1}, ignore);
    right = setdiff(sides{2}, ignore);
    score = 0;
    for i = find(network.N(:,j))'
      ids = compound_kegg_lists{i};
      if isempty(ids), continue; end
      model_side = sign(network.N(i,j));          % -1 substrate, +1 product
      in_left  = any(ismember(ids, left));
      in_right = any(ismember(ids, right));
      if in_left && ~in_right,  score = score - model_side; end   % substrate on the left: equal
      if in_right && ~in_left,  score = score + model_side; end   % product on the right: equal
    end
    if score ~= 0, info.formula_orientation(j) = sign(score); end
  end
end

% combine

for j = 1:n_reactions
  if isfinite(info.formula_orientation(j))
    orientation(j) = info.formula_orientation(j);
    method{j} = 'formula';
  elseif options.use_annotation && isfinite(stated_sign(j))
    orientation(j) = stated_sign(j);
    method{j} = 'annotation';
  end
end

info.conflicts = find(isfinite(info.formula_orientation) & isfinite(stated_sign) & info.formula_orientation ~= stated_sign);

if options.verbose && ~isempty(info.conflicts)
  names = network.actions(info.conflicts);
  warning(sprintf(['mnt_reaction_kegg_orientation: in %d reactions, the stated KEGG orientation contradicts the reaction formula ' ...
                   '(the orientation of the formula is used): %s'], length(info.conflicts), strjoin(column(names)', ', ')));
end


% ------------------------------------------------------------------

function equations = kegg_equations(files)

% containers.Map: KEGG reaction ID -> {left compound IDs, right compound IDs}
% (files are read once per Matlab session)

persistent cache

if isempty(files)
  files = {fullfile(fileparts(mfilename('fullpath')), 'kegg_reaction_equations.tsv')};
  cache_dir = getenv('MODELING_TOOLKIT_CACHE');
  if isempty(cache_dir), cache_dir = fullfile(char(java.lang.System.getProperty('user.home')), '.cache', 'modeling-toolkit'); end
  toolkit_file = fullfile(cache_dir, 'annotation-data', 'kegg_reaction_equations.tsv');
  if exist(toolkit_file, 'file'), files = [{toolkit_file}, files]; end
end
if ischar(files), files = {files}; end

key = strjoin(files, '|');
if isempty(cache), cache = containers.Map(); end
if isKey(cache, key), equations = cache(key); return; end

equations = containers.Map();
for f = 1:length(files)
  if ~exist(files{f}, 'file'), continue; end
  fid = fopen(files{f}, 'r', 'n', 'UTF-8');
  header = {};
  while true
    line = fgetl(fid);
    if ~ischar(line), break; end
    if isempty(line) || line(1) == '%', continue; end
    if strncmp(line, '!!', 2), header = {}; continue; end
    cells = strsplit(line, sprintf('\t'), 'CollapseDelimiters', false);
    if line(1) == '!' && isempty(header), header = cells; continue; end
    i_id = find(strcmp(header, '!ID')); i_eq = find(strcmp(header, '!Equation'));
    if isempty(i_id) || isempty(i_eq) || length(cells) < max(i_id, i_eq), continue; end
    id = strtrim(cells{i_id});
    if isKey(equations, id), continue; end   % earlier files have priority
    sides = strsplit(cells{i_eq}, '<=>');
    if length(sides) ~= 2, continue; end
    equations(id) = {regexp(sides{1}, 'C\d{5}', 'match'), regexp(sides{2}, 'C\d{5}', 'match')};
  end
  fclose(fid);
end
cache(key) = equations;
