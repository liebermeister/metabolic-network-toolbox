% Consistency checks of models with kinetic data and metabolic states
%
% Wrapper (the same series of checks as the Python command 'modeling-toolkit check-model-consistency')
%   mnt_check_model_consistency   - Run all checks for which data are available; Markdown report and warnings
%
% Elementary checks (used by the wrapper and by older check functions, see below)
%   mnt_check_stationarity        - Internal metabolites balanced by the fluxes (N_int v = 0)
%   mnt_check_value_ranges        - Values positive / non-negative and within lower and upper bounds
%   mnt_check_wegscheider         - Wegscheider conditions for equilibrium constants (or reaction Gibbs energies)
%   mnt_check_thermodynamic_data  - Keq, dmu0, mu0, dmu and concentrations agree
%   mnt_check_haldane             - Haldane relationships (Keq = kcat+/kcat- prod KM^n) and KV = sqrt(kcat+ kcat-)
%   mnt_check_driving_forces      - Flux directions agree with the driving forces (sign(v) = -sign(dmu))
%   mnt_check_rate_laws           - Fluxes agree with the rate laws (network_velocities)
%
% Older functions that now call these elementary checks (names and outputs unchanged):
%   flux_check_stationarity, mnt_check_flux_constraints  -> mnt_check_stationarity
%   mnt_check_feasibility                                 -> mnt_check_wegscheider, mnt_check_driving_forces,
%                                                            mnt_check_thermodynamic_data
%   modular_rate_law_haldane, modular_rate_law_haldane_kcat -> mnt_check_haldane
% Different questions, not redundant: thermo_feasible_flux, eba_feasible, eba_feasible_lp (does SOME feasible dmu
% exist for a flux distribution?), mnt_check_velocities_ma_ratios (several states), network_check_consistency
% (does the network admit feasible fluxes at all?).
