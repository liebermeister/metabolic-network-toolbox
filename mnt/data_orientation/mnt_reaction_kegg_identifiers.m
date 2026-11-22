function ids = mnt_reaction_kegg_identifiers(network)

% MNT_REACTION_KEGG_IDENTIFIERS KEGG reaction IDs of the model reactions, with their orientation, for output files
%
% ids = mnt_reaction_kegg_identifiers(network)
%
% Returns the entries of a column !Reaction:Identifiers:kegg.reaction (or !ReactionIdentifiers:kegg.reaction)
% for the model reactions: plain IDs (e.g. R01015) for reactions oriented as the KEGG reaction, JSON strings
% (e.g. ["R01015","orientation-reversed"]) for reactions in the reverse orientation. In SBtab 1.1 and later,
% a plain ID states the KEGG orientation; writing plain IDs for reversed model reactions would make
% kinetic_data_load (KEGG matching) convert the values (kcat+/kcat- exchanged, Keq inverted, flux signs
% changed) when the file is read again.
%
% Orientation of the model reactions relative to KEGG: network.reaction_KEGG_orientation if given (set by
% sbtab_to_network from the model annotation), otherwise computed from the reaction formulas and the KEGG
% equations (mnt_reaction_kegg_orientation); reactions with unknown orientation get plain IDs (as in
% network_to_sbtab).
%
% Output: column cell array of strings ({} if network has no field reaction_KEGGID)
%
% See also network_to_sbtab, modular_rate_law_to_sbtab, state_data_save, mnt_reaction_kegg_orientation

ids = {};
if ~isfield(network, 'reaction_KEGGID'), return; end

ids = column(network.reaction_KEGGID);
ids(~cellfun(@ischar, ids)) = {''};
ids = column(sbtab_reaction_identifiers_parse(ids));   % plain IDs (entries may already be JSON strings)

if isfield(network, 'reaction_KEGG_orientation') && length(network.reaction_KEGG_orientation) == length(ids)
  o = column(network.reaction_KEGG_orientation);
elseif isfield(network, 'N')
  o = column(mnt_reaction_kegg_orientation(network, struct('use_annotation', 0)));
else
  return
end

if any(o == -1)
  ids = column(sbtab_reaction_identifiers_format(ids, o));
end
