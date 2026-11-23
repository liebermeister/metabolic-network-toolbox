function [reactions, is_non_enzymatic] = network_non_enzymatic_reactions(network)

% NETWORK_NON_ENZYMATIC_REACTIONS Non-enzymatic reactions of a network (reaction IDs and logical index)
%
% [reactions, is_non_enzymatic] = network_non_enzymatic_reactions(network)
%
% network           MNT network struct
% reactions         column cell array of reaction IDs: network.non_enzymatic_reactions if this field
%                   exists, otherwise {}
% is_non_enzymatic  logical column vector over network.actions
%
% Non-enzymatic reactions are reactions that the model treats as not catalysed by an enzyme:
% diffusion, spontaneous reactions, and pseudo or lumped reactions (e.g. ATP maintenance). They have
% no enzyme and no enzyme cost (e.g. enzyme cost weight 0 in enzyme cost minimisation). Biomass
% reactions are declared separately (network.biomass_reactions, see network_biomass_reactions).
%
% The field network.non_enzymatic_reactions is read from and written to the attribute
% NonEnzymaticReactionID of the SBtab Reaction table (comma-separated list), see sbtab_to_network
% and network_to_sbtab.

reactions = {};
if isfield(network, 'non_enzymatic_reactions')
  reactions = cellstr(network.non_enzymatic_reactions);
end
reactions = reactions(:);
is_non_enzymatic = ismember(network.actions(:), reactions);
