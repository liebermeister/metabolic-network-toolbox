function [ok, mismatch, ind_violated] = mnt_check_stationarity(N, ind_int, v, rtol, atol)

% [ok, mismatch, ind_violated] = mnt_check_stationarity(N, ind_int, v, rtol, atol)
%
% Check whether the fluxes v (one column per flux distribution) balance the internal metabolites ind_int:
% |N(ind_int,:) * v| <= atol + rtol * (largest flux term of the metabolite)
%
% mismatch       N(ind_int,:) * v (rows: internal metabolites)
% ind_violated   logical matrix (rows: internal metabolites) of violated balances
%
% Default tolerances: rtol = 0.01, atol = 10^-9; for a pure absolute tolerance, set rtol = 0

eval(default('rtol','0.01','atol','10^-9'));

N_int    = full(N(ind_int,:));
mismatch = N_int * v;
ind_violated = false(size(mismatch));
for it = 1:size(v,2)
  scale = max(abs(N_int .* repmat(v(:,it)', size(N_int,1), 1)), [], 2);
  ind_violated(:,it) = abs(mismatch(:,it)) > atol + rtol * scale;
end
ind_violated(~isfinite(mismatch)) = false;
ok = ~any(ind_violated(:));
