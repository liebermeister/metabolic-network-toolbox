function [ok, violation, K, ind_used] = mnt_check_wegscheider(N, x, tol)

% [ok, violation, K, ind_used] = mnt_check_wegscheider(N, x, tol)
%
% Check the Wegscheider conditions K' * x = 0, where the columns of K span the cycles (null space) of the
% stoichiometric matrix N (all metabolites, including external ones) restricted to the reactions with known
% values. x: log equilibrium constants, standard reaction Gibbs energies, or reaction Gibbs energies (one column
% per state; reactions with NaN values in any column are left out).
%
% violation  K' * x(ind_used,:)  (one row per cycle)
% tol        tolerance for |violation| (default: log(1.01), suitable for log equilibrium constants)

eval(default('tol','log(1.01)'));

ind_used  = find(all(isfinite(x), 2));
K         = null(full(N(:, ind_used)));
violation = K' * x(ind_used,:);
ok        = all(abs(violation(:)) <= tol);
