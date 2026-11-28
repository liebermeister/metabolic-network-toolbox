function network = netgraph_metabolite_curves(network, t, values, varargin)

% NETGRAPH_METABOLITE_CURVES Draw a network with metabolite time courses as small curves next to the metabolites
%
% network = netgraph_metabolite_curves(network, t, values, options)
% network = netgraph_metabolite_curves(network, t, values, 'name1', value1, ...)
%
%   t        time points (vector)
%   values   matrix (metabolites x time points), for example log2 fold changes of the concentrations
%            (rows of nan values, e.g. for external or unmeasured metabolites, are not shown)
%   options  graphics options of netgraph_draw (struct or name-value pairs), in particular the options
%            metcurves_* (baseline, common or individual scale, size and position of the curve boxes, colours,
%            filling; see 'help netgraph_draw')
%
% Each curve is drawn in a small box below the name label of its metabolite, with a thin grey baseline
% (metcurves_baseline, default 0; use 1 for fold changes) and the area between curve and baseline lightly
% filled. By default, all curves share one scale, so that sizes of changes can be compared between
% metabolites; curves ending above the baseline are red, curves ending below are blue.
%
% The same can be done with netgraph_draw(network, 'metcurves', values, 'metcurves_t', t, ...), e.g. in
% combination with other options (metvalues, arrowvalues, ...).
%
% Example:
%   netgraph_metabolite_curves(network, t, log2(c_t ./ c_t(:,1)), 'arrowstyle', 'none')
%
% See also: netgraph_draw, netgraph_concentrations, netgraph_movie

gp = netgraph_options(varargin, network);
gp.metcurves   = values;
gp.metcurves_t = t;
network = netgraph_draw(network, gp);
