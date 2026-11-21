function modular_rate_law_haldane(network,kinetics,fignum)

% modular_rate_law_haldane(network,kinetics,fignum)
%
% Check the Haldane relationships of modular rate laws (default kinetics: network.kinetics); violations are
% displayed and plotted
%
% See also: mnt_check_haldane (elementary check), modular_rate_law_haldane_kcat, mnt_check_model_consistency

eval(default('kinetics','[]','fignum','9999'));

if isempty(kinetics), kinetics = network.kinetics; end

network.kinetics = kinetics;


epsilon = 0.001;   % tolerance for differences of log10 values

[haldane_ok, ~, Keq_from_Haldane] = mnt_check_haldane(network.N, rmfield_if(network.kinetics, 'KV'), ...
                                                      epsilon * log(10));

if ~haldane_ok
  [dum,ind] = sort(-abs(log10([network.kinetics.Keq./Keq_from_Haldane])));
  ind = ind(dum<-epsilon);
  figure(fignum);
  plot(log10(network.kinetics.Keq),log10(Keq_from_Haldane),'.');
  text(log10(network.kinetics.Keq(ind)), log10(Keq_from_Haldane(ind)), strrep(network.actions(ind),'_','-'));
  xlabel('log10 Keq in model'); ylabel('log10 Keq obtained from Haldane relationship');
  title(sprintf('Some Haldane relationships are violated! (at precision %f)',epsilon));
  keq = network.kinetics.Keq
  Keq_from_Haldane
  display(sprintf('- (modular_rate_law_haldane.m): Some Haldane relationships are violated! (difference of log10 Keq values > %f)',epsilon))
else
  % display('All Haldane relationships are satisfied')
end


% ------------------------------------------------------------------

function kinetics = rmfield_if(kinetics, field)
% only the Haldane relationship for Keq is checked here (KV: modular_rate_law_haldane_kcat)
if isfield(kinetics, field), kinetics = rmfield(kinetics, field); end
