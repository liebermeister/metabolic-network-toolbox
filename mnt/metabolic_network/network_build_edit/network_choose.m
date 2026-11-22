function [subnetwork, indm, indr] = network_choose(network,indm,indr,strict)

% NETWORK_CHOOSE Choose a subnetwork, including all metabolites of its reactions
%
% [subnetwork,indm,indr] = network_choose(network,indm,indr,strict)
%
% Choose subnetwork containing metabolites/reactions with the (old) indices
% indm (for metabolites) and indr (for reactions)
%
% as well as all other metabolites taking part in these reactions
% unless strict=0
%
% indr is normally a list of reaction indices; for automatic choices, set it to 'add_all' or 'add_double'
%
% See also: network_subnetwork, network_remove

if ~exist('indr','var'),   indr = 'add_double'; end
if ~exist('strict','var'), strict = 0; end

[nm,nr] = size(network.N);

% ------------------------------------------------------------
% update indm and indr

if ~strict
  if ischar(indr)
    switch indr
      case 'add_all'
        disp('Adding all reactions connected to any of the metabolites');
        indr = find(sum(abs(network.N(indm,:)),1));
      case 'add_double'
        disp('Adding all reactions connected to at least two metabolites');
        indr = find(sum((network.N(indm,:)~=0),1)>1);
    end
  end
  indm = union(indm,find(sum(abs(network.N(:,indr)),2)));
end


% ------------------------------------------------------------
% normal fields

if nm ~=nr
  fn = fieldnames(network);
  for it = 1:length(fn)
    if prod(double(size(network.(fn{it})) == [1,1]))
      subnetwork.(fn{it}) = network.(fn{it});
    end
    if prod(double(size(network.(fn{it})) == [nm,1]))
      subnetwork.(fn{it}) = network.(fn{it})(indm);
    end
    if prod(double(size(network.(fn{it})) == [nr,1]))
      subnetwork.(fn{it}) = network.(fn{it})(indr);
    end
    if prod(double(size(network.(fn{it})) == [nm,nr]))
      subnetwork.(fn{it}) = network.(fn{it})(indm,indr);
    end
    if prod(double(size(network.(fn{it})) == [nr,nm]))
      subnetwork.(fn{it}) = network.(fn{it})(indr,indm);
    end
  end
else
  dummi                  = zeros(1,length(network.metabolites));
  subnetwork.metabolites = network.metabolites(indm);
  subnetwork.actions     = network.actions(indr);
  subnetwork.N           = network.N(indm,indr);
  subnetwork.reversible  = network.reversible(indr);
  dummi(find(network.external))=1;
  subnetwork.external   = bit_vector(find(dummi(indm)),length(subnetwork.metabolites));

  if isfield(network,'metabolite_NameForPlots'), subnetwork.metabolite_NameForPlots = network.metabolite_NameForPlots(indm); end
  if isfield(network,'reaction_NameForPlots'),   subnetwork.reaction_KEGGID   = network.reaction_NameForPlots(indr); end
  if isfield(network,'metabolite_KEGGID'), subnetwork.metabolite_KEGGID = network.metabolite_KEGGID(indm); end
  if isfield(network,'reaction_KEGGID'),   subnetwork.reaction_KEGGID   = network.reaction_KEGGID(indr); end
  if isfield(network,'reaction_BIGGID'),   subnetwork.reaction_BIGGID   = network.reaction_BIGGID(indr); end
  if isfield(network,'reaction_KEGG_orientation'), subnetwork.reaction_KEGG_orientation = network.reaction_KEGG_orientation(indr); end
  if isfield(network,'reaction_BIGG_orientation'), subnetwork.reaction_BIGG_orientation = network.reaction_BIGG_orientation(indr); end
  if isfield(network,'EC'),                subnetwork.EC                = network.EC(indr); end
  if isfield(network,'formulae'),          subnetwork.formulae          = network.formulae(indr); end
  if isfield(network,'index'),             subnetwork.index             = network.index(indr); end

  if isfield(network,'regulation_matrix')
    subnetwork.regulation_matrix = network.regulation_matrix(indr,indm);
  end
  % square networks (nm == nr; since 2026-11-22): further vector fields whose name says whether they refer to
  % metabolites (metabolite_*) or reactions (reaction_*), e.g. metabolite_BIGGID, metabolite_compartments,
  % metabolite_names, reaction_names (before, these fields were dropped)
  fn = fieldnames(network);
  for it = 1:length(fn)
    if isfield(subnetwork, fn{it}), continue; end
    if ~isequal(size(network.(fn{it})), [nm,1]), continue; end
    if strncmp(fn{it}, 'metabolite', 10)
      subnetwork.(fn{it}) = network.(fn{it})(indm);
    elseif strncmp(fn{it}, 'reaction', 8)
      subnetwork.(fn{it}) = network.(fn{it})(indr);
    end
  end
end


% ------------------------------------------------------------
% fields that do not refer to single metabolites or reactions (since 2026-11-17; before, compartments
% and compartment_sizes were dropped): compartments are kept; biomass reactions are restricted to the
% chosen reactions

if isfield(network,'compartments'),      subnetwork.compartments      = network.compartments;      end
if isfield(network,'compartment_sizes'), subnetwork.compartment_sizes = network.compartment_sizes; end
if isfield(network,'biomass_reactions')
  subnetwork.biomass_reactions = network.biomass_reactions(ismember(network.biomass_reactions, subnetwork.actions));
end

% ------------------------------------------------------------
% graphics fields

if isfield(network,'graphics_par')
  subnetwork = netgraph_make_graph(subnetwork);
  subnetwork.graphics_par.x  = network.graphics_par.x(:,[indm; nm+indr] );
  subnetwork.graphics_par.m  = network.graphics_par.m([indm; nm+indr] ,[indm; nm+indr] );
  subnetwork.graphics_par.db = network.graphics_par.db([indm; nm+indr] ,[indm; nm+indr] );
end


% ------------------------------------------------------------
% kinetics field

if isfield(network,'kinetics')
  subnetwork.kinetics    = network.kinetics;

  switch subnetwork.kinetics.type
    case 'mass-action'
      subnetwork.kinetics.k_fwd = subnetwork.kinetics.k_fwd(indr);
      subnetwork.kinetics.k_bwd = subnetwork.kinetics.k_bwd(indr);
    case 'numeric'
      subnetwork.kinetics.use_only_act = indr;
      subnetwork.kinetics.use_only_met = indm;
      subnetwork.kinetics.n_met_tot    = length(indm);
    case 'saturated'
      subnetwork.kinetics.reactions = subnetwork.kinetics.reactions(indr);
    case 'kinetic_strings'
      subnetwork.kinetics = submodel_kinetic_strings(subnetwork.kinetics,length(network.metabolites),indm,indr);
    case {'cs','ms','rp','ma','fm'}
      subnetwork.kinetics = modular_reduce_to_subnetwork(network.kinetics,indm,indr);
    otherwise
      error(sprintf('Kinetics type %s not supported in subnetwork selection',subnetwork.kinetics.type));
  end
end
