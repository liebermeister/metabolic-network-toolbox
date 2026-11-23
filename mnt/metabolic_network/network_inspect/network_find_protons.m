function ind_protons = network_find_protons(network)

% NETWORK_FIND_PROTONS Find the metabolite indices of protons (H+)
%
% ind_protons = network_find_protons(network)
%
% Like water, protons are not counted when thermodynamic quantities (Keq, dmu0, mu0) are converted
% between standard concentrations: thermodynamic data are usually "transformed" quantities at a fixed
% pH (e.g. from eQuilibrator), in which the proton concentration is fixed and does not appear
% (see network_find_water_and_protons, standard_concentration_convert).
%
% A metabolite is a proton if
%  o its KEGG ID is C00080 or its ChEBI ID is 15378 or 24636 (fields metabolite_KEGGID,
%    Compound_Identifiers, Identifiers_kegg_compound, metabolite_ChEBI), or
%  o its name (fields metabolite_names, Compound_Name; any case) is "H+", "H(+)", "proton", "hydron"
%    or "hydrogen ion", or its BiGG ID (field metabolite_BIGGID) is "h", or
%  o its ID (field metabolites), after removing an "M_" prefix and a compartment suffix ("_c",
%    "[c]", "(c)"), is "h+", "h(+)", "proton", "hydron", or "h" when the ID has a compartment suffix
%    or an "M_" prefix (BiGG style, e.g. "h_c", "M_h_c"); a bare ID "H" is not taken as a proton,
%    since small test models use letters as metabolite names.
% Protons in several compartments give several indices.

nm = length(network.metabolites);
is_proton = false(nm,1);
proton_names = {'h+','h(+)','proton','hydron','hydrogen ion','h_plus','hplus'};

for name_field = {'metabolites','metabolite_names','Compound_Name','metabolite_BIGGID'}
  f = name_field{1};
  if ~isfield(network, f), continue; end
  names = network.(f);
  if ~iscell(names) || length(names) ~= nm, continue; end
  for i = 1:nm
    if ~ischar(names{i}), continue; end
    n0 = lower(strtrim(names{i}));
    n  = regexprep(n0, '^m_', '');
    n  = regexprep(n, '(_[a-z]{1,2}|\[[a-z0-9_]+\]|\([a-z0-9_]+\))$', '');
    if any(strcmp(n0, proton_names)) || any(strcmp(n, proton_names))
      is_proton(i) = true;
    elseif strcmp(n, 'h')
      bigg_style = ~strcmp(n0, 'h');   % prefix M_ or compartment suffix was removed
      if strcmp(f, 'metabolite_BIGGID') || (strcmp(f, 'metabolites') && bigg_style)
        is_proton(i) = true;
      end
    end
  end
end

for id_field = {'metabolite_KEGGID','Compound_Identifiers','Identifiers_kegg_compound','metabolite_ChEBI'}
  f = id_field{1};
  if ~isfield(network, f), continue; end
  ids = network.(f);
  if ~iscell(ids) || length(ids) ~= nm, continue; end
  for i = 1:nm
    if ~ischar(ids{i}), continue; end
    tokens = regexp(lower(ids{i}), '[^\s,;|]+', 'match');
    tokens = regexprep(tokens, '^(kegg\.compound|kegg|chebi:chebi|chebi)[:_]', '');
    if any(strcmp(tokens, 'c00080')) || any(strcmp(tokens, '15378')) || any(strcmp(tokens, '24636'))
      is_proton(i) = true;
    end
  end
end

ind_protons = find(is_proton);
