function [ok, ind_keq, keq_haldane, ind_kv, kv_computed] = mnt_check_haldane(N, kinetics, tol)

% [ok, ind_keq, keq_haldane, ind_kv, kv_computed] = mnt_check_haldane(N, kinetics, tol)
%
% Check the Haldane relationships of modular rate laws (kinetics fields Kcatf, Kcatr, KM, Keq; optional KV):
%   Keq = Kcatf / Kcatr * prod_i KM_i^n_i           (keq_haldane, via modular_kcat_to_KV_Keq)
%   KV  = sqrt(Kcatf * Kcatr)                         (kv_computed)
% tol: tolerance for differences of natural logarithms (default: log(1.01))
% ind_keq, ind_kv: indices of reactions violating the relationships (reactions with NaN values are ignored)

eval(default('tol','log(1.01)'));

[~, kv_computed, keq_haldane] = modular_kcat_to_KV_Keq(N, kinetics);
d_keq   = abs(log(kinetics.Keq(:)) - log(keq_haldane(:)));
ind_keq = find(d_keq > tol);
ind_kv  = [];
if isfield(kinetics, 'KV') && ~isempty(kinetics.KV)
  ind_kv = find(abs(log(kinetics.KV(:)) - log(kv_computed(:))) > tol);
end
ok = isempty(ind_keq) && isempty(ind_kv);
