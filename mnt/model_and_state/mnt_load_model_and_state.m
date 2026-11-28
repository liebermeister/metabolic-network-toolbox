function [network, v, c, keq, theta, networkG, identity, units] = mnt_load_model_and_state(model_state_file, filetype)

% [network, v, c, keq, theta, networkG, identity, units] = mnt_load_model_and_state(model_state_file, filetype)
%
% Returned values are in mM (c), mM/s (v) and for the standard concentration 1 mM (keq), converted from the units
% declared in the file. units (since 2026-11-28): the units declared in the file (struct with fields concentration,
% flux, keq_standard_concentration; '' if not declared, in which case mM, mM/s and 1 mM are assumed; .mat files:
% the variable units, written by mnt_save_model_and_state since 2026-11-28, where the values are always in mM,
% mM/s, 1 mM). Callers can require declared units by checking this output.
%
% Load a model (network struct) and its reference state from a .mat, SBtab or SBML file
%
% model_state_file  file name; the file type is recognised by the extension:
%                     .mat          Matlab file with variables network, v, c, keq (and optionally
%                                   networkG; a field of a struct is not enough)
%                     .tsv, .csv    SBtab file (sbtab_network_state_load)
%                     .xml, .sbml   SBML file  (sbml_network_state_load)
% filetype          (optional) 'matlab', 'sbtab' or 'sbml', for files with other extensions
%
% Outputs
%   network   network struct
%   v         fluxes
%   c         metabolite concentrations
%   keq       equilibrium constants; for SBtab and SBML files without equilibrium constants,
%             computed from the reaction Gibbs free energies
%   theta     thermodynamic forces -dG/RT: theta = log(keq) - network.N' * log(c)
%             (fluxes v must be conformal with theta)
%   networkG  network struct with graphics information: variable networkG of a .mat file, or rebuilt
%             from the table NetworkLayout of an SBtab file (netgraph_layout_from_table; since 2026-11-17);
%             otherwise []
%   identity  struct with what the file says about itself (fields Model, ModelVariant, ReferenceState,
%             ReferenceStateVariant, Description, ...; written by mnt_save_model_and_state, option identity):
%             attributes of the SBtab document line, or the variable identity of a .mat file; struct() if
%             the file contains none (and always for SBML files)
%
% Files without state (e.g. basic network models written by mnt_save_model_and_state with empty v, c,
% keq): v, c (NaN or empty), keq and theta are returned as written in the file; keq and theta are empty
% if the file contains neither equilibrium constants nor reaction Gibbs free energies.
%
% See also: mnt_save_model_and_state

eval(default('filetype','[]'));

if isempty(filetype)
  [~, ~, ext] = fileparts(model_state_file);
  switch lower(ext)
    case '.mat',            filetype = 'matlab';
    case {'.tsv','.csv'},   filetype = 'sbtab';
    case {'.xml','.sbml'},  filetype = 'sbml';
    otherwise
      error('Unknown file extension "%s"; please give the file type (''matlab'', ''sbtab'' or ''sbml'')', ext);
  end
end

networkG = [];
dmu      = [];
identity = struct;
units    = struct('concentration', '', 'flux', '', 'keq_standard_concentration', '');

switch filetype
  case 'matlab'
    X        = load(model_state_file);
    network  = X.network;
    v        = X.v;
    c        = X.c;
    keq      = X.keq;
    if isfield(X,'networkG'), networkG = X.networkG; end
    if isfield(X,'identity'), identity = X.identity; end
    if isfield(X,'units'),    units = X.units; end
    if isfield(units,'concentration') && ~isempty(units.concentration) && ~strcmp(units.concentration, 'mM') || ...
       isfield(units,'flux') && ~isempty(units.flux) && ~strcmp(units.flux, 'mM/s')
      error('%s: .mat model files must contain values in mM and mM/s (variable units)', model_state_file);
    end
  case 'sbtab'
    [network, c, v, dmu, keq, ~, units] = sbtab_network_state_load(model_state_file);
    sbtab_doc = sbtab_document_load(model_state_file);
    if any(strcmp('NetworkLayout', sbtab_document_get_table_names(sbtab_doc)))
      networkG = netgraph_layout_from_table(network, sbtab_document_get_table(sbtab_doc, 'NetworkLayout'));
    end
    if isfield(sbtab_doc, 'attributes') && isstruct(sbtab_doc.attributes)
      identity = mnt_model_identity_clean(rmfield_if(sbtab_doc.attributes, {'Document', 'Date', 'SBtabVersion'}));
    end
  case 'sbml'
    [network, c, v, dmu, keq, ~, units] = sbml_network_state_load(model_state_file);
  otherwise
    error('Unknown file type "%s" (allowed: ''matlab'', ''sbtab'', ''sbml'')', filetype);
end

if isempty(keq) && ~isempty(dmu) && ~all(isnan(dmu))
  dmu0 = dmu - RT * network.N' * log(c);
  keq  = exp(-dmu0/RT);
end

if isempty(keq) || isempty(c)
  theta = [];
else
  theta = log(keq) - network.N' * log(c);
end


% -----------------------------------------------------------

function s = rmfield_if(s, names)
s = rmfield(s, intersect(fieldnames(s), names));
