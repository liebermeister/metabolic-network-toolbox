function isStationary = flux_check_stationarity(network,v,chop_epsilon)

% isStationary = flux_check_stationarity(network,v,chop_epsilon)
%
% Check whether a flux distribution v is stationary at the internal metabolites
% (tolerance chop_epsilon, default 10^-10)
%
% See also: mnt_check_stationarity (elementary check), mnt_check_model_consistency

if find(~isfinite(v))
  display('Flux contains NaN values');
end

eval(default('chop_epsilon','10^-10'));


ind_int  = find(network.external==0);
[~, mismatch, ind_violated] = mnt_check_stationarity(network.N, ind_int, v, 0, chop_epsilon);
ind_int  = ind_int(ind_violated);
mismatch = mismatch(ind_violated);
isStationary = [norm(mismatch) < 0.005 * norm(v)];

if ~isStationary
  display('Internal metabolites not balanced:');
  print_matrix(mismatch, network.metabolites(ind_int))
  norm_mismatch = norm(mismatch)
  norm_v = norm(v)
end
