function [ok, ind_against, ind_no_force, ind_inactive_with_force] = mnt_check_driving_forces(v, dmu, v_tol, dmu_tol)

% [ok, ind_against, ind_no_force, ind_inactive_with_force] = mnt_check_driving_forces(v, dmu, v_tol, dmu_tol)
%
% Check whether the fluxes v agree with the reaction Gibbs energies dmu (matrices: one column per state):
% active reactions (|v| > v_tol) need sign(v) = -sign(dmu) with |dmu| > dmu_tol.
%
% ind_against              logical matrix: active reactions with a flux against the driving force
% ind_no_force             logical matrix: active reactions without driving force (|dmu| <= dmu_tol)
% ind_inactive_with_force  logical matrix: inactive reactions with non-zero driving force (allowed only if the
%                          enzyme is absent; not counted as a violation)
% NaN values are ignored. Defaults: v_tol = 0, dmu_tol = 0.

eval(default('v_tol','0','dmu_tol','0'));

known  = isfinite(v) & isfinite(dmu);
active = abs(v) > v_tol & known;
ind_no_force = active & abs(dmu) <= dmu_tol;
ind_against  = active & ~ind_no_force & sign(v) == sign(dmu);
ind_inactive_with_force = known & ~active & abs(dmu) > dmu_tol;
ok = ~any(ind_against(:)) && ~any(ind_no_force(:));
