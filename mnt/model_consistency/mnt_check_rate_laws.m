function [ok, ind_violated, v_rate_law] = mnt_check_rate_laws(network, c, v, kinetics, rtol, atol)

% [ok, ind_violated, v_rate_law] = mnt_check_rate_laws(network, c, v, kinetics, rtol, atol)
%
% Check whether the fluxes v agree with the rate laws (kinetics, default network.kinetics; rates computed by
% network_velocities for the metabolite concentrations c; one column per state).
% |v - v_rate_law| <= atol + rtol * max(|v|, |v_rate_law|); default rtol = 0.01, atol = 10^-9

eval(default('kinetics','network.kinetics','rtol','0.01','atol','10^-9'));

v_rate_law = nan(size(v));
for it = 1:size(c,2)
  v_rate_law(:,it) = network_velocities(c(:,it), network, kinetics);
end
ind_violated = abs(v - v_rate_law) > atol + rtol * max(abs(v), abs(v_rate_law));
ind_violated(~isfinite(v) | ~isfinite(v_rate_law)) = false;
ok = ~any(ind_violated(:));
