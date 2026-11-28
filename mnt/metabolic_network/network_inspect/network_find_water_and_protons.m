function ind = network_find_water_and_protons(network)

% NETWORK_FIND_WATER_AND_PROTONS Metabolite indices of water and protons (H+)
%
% ind = network_find_water_and_protons(network)
%
% Water and protons are not counted in conversions of thermodynamic quantities between standard
% concentrations (and in the corresponding unit conversions of equilibrium constants): water has
% activity 1, and the proton concentration is fixed by the pH in transformed thermodynamic data
% (Keq', dmu0'; e.g. from eQuilibrator). Since 2026-11-23 (before: water only).
%
% Better still, models for kinetic and thermodynamic calculations do not contain water and protons
% at all (modeling-toolkit streamline, option --remove-water-protons).
%
% See also network_find_water, network_find_protons, standard_concentration_convert

ind = unique([network_find_water(network); network_find_protons(network)]);
