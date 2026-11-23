function [reactions, is_non_enzymatic] = network_non_enzymatic_reactions(network)

% NETWORK_NON_ENZYMATIC_REACTIONS Non-enzymatic reactions of a network (reaction IDs and logical index)
%
% [reactions, is_non_enzymatic] = network_non_enzymatic_reactions(network)
%
% network           MNT network struct
% reactions         column cell array of the IDs of non-enzymatic reactions ({} if the network has no
%                   field reaction_is_non_enzymatic)
% is_non_enzymatic  logical column vector over network.actions
%
% Non-enzymatic reactions are reactions that the model treats as not catalysed by an enzyme:
% diffusion, spontaneous reactions, and pseudo or lumped reactions (e.g. ATP maintenance). They have
% no enzyme and no enzyme cost (e.g. enzyme cost weight 0 in enzyme cost minimisation). Biomass
% reactions are declared separately (network.biomass_reactions, see network_biomass_reactions).
%
% The field network.reaction_is_non_enzymatic (logical over network.actions) is read from and written
% to the Boolean column !IsNonEnzymatic of the SBtab Reaction table, see sbtab_to_network and
% network_to_sbtab.

is_non_enzymatic = false(length(network.actions), 1);
if isfield(network, 'reaction_is_non_enzymatic') && ~isempty(network.reaction_is_non_enzymatic)
  is_non_enzymatic = logical(network.reaction_is_non_enzymatic(:));
end
reactions = network.actions(is_non_enzymatic);
reactions = reactions(:);
