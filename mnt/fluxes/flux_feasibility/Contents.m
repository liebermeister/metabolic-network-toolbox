% Functions for checking the feasibility of flux distributions
%
%   flux_check_stationarity         Check if given flux mode is stationary (uses mnt_check_stationarity)
%   eba_feasible_lp                 Does a flux distribution admit feasible reaction Gibbs energies? (linear program)
%   eba_feasible                    Does a flux distribution admit feasible reaction Gibbs energies? (cycles)
%   mnt_check_feasibility           Check given v, delta_mu, mu0, c (uses mnt_check_wegscheider,
%                                   mnt_check_driving_forces, mnt_check_thermodynamic_data)
%   mnt_check_flux_constraints      Check flux bounds, signs, thermodynamics, stationarity
%   mnt_check_velocities_ma_ratios  Check fluxes and mass-action ratios in several states
%   thermo_feasible_flux            Check if a flux distribution is thermodynamically feasible (EBA)
%
% Consistency checks of models with data (fluxes, concentrations, kinetic constants): folder model_consistency
% (wrapper mnt_check_model_consistency)
