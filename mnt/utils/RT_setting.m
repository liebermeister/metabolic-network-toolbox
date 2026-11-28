function [value, is_default] = RT_setting(new_value)

% [value, is_default] = RT_setting(new_value)
%
% User setting of RT (kJ/mol), used by RT() without argument and thus by all MNT functions (and the
% packages built on MNT) that compute RT * ln(...) or exp(-x/RT)
%
%   RT_setting(2.5)        set RT to 2.5 kJ/mol
%   RT_setting('310.15 K') set RT by a temperature (RT = R * T); also '37 °C'; '2480 J/mol' and '2.48 kJ/mol' are
%                          read as RT values; other units give an error; numbers > 100 (without unit) are read
%                          as temperatures in K
%   RT_setting([])         back to the default R * 298.15 K
%   value = RT_setting     current value; is_default = true if no user value is set
%
% The setting holds for the Matlab session (stored with setappdata(0, ...)). Workflow functions
% (modeling-workflows) set it from the option 'RT' of their Config table and restore the previous
% value afterwards; tables written by them state the value in the attribute RT (e.g. RT='2.47896 kJ/mol').
%
% See also RT, ncsp_constants

key = 'mnt_RT_setting';
if nargin > 0
  if isempty(new_value)
    if isappdata(0, key), rmappdata(0, key); end
  else
    v = rt_value(new_value);
    if ~(isscalar(v) && isfinite(v) && v > 0)
      error('RT_setting: invalid value for RT');
    end
    setappdata(0, key, v);
  end
end

if isappdata(0, key)
  value = getappdata(0, key); is_default = false;
else
  constants = ncsp_constants;
  value = constants.R * 298.15; is_default = true;
end


% ------------------------------------------------------------

function v = rt_value(x)

constants = ncsp_constants;
if ischar(x) || isstring(x)
  x = strtrim(char(x));
  tok = regexp(x, '^([-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?)\s*(.*)$', 'tokens', 'once');
  if isempty(tok), error('RT_setting: cannot read ''%s'' (expected e.g. ''2.48 kJ/mol'' or ''310.15 K'')', x); end
  number = str2double(tok{1}); unit = strrep(tok{2}, ' ', '');
  switch unit
    case '',                                       v = number; % no unit: kJ/mol, or K if > 100 (below)
    case {'kJ/mol', 'kJ*mol^-1', 'kJmol^-1'},     v = number; return
    case {'J/mol', 'J*mol^-1', 'Jmol^-1'},        v = number / 1000; return
    case 'K',                                      v = constants.R * number; return
    case {'°C', 'C', 'degC', 'celsius'},          v = constants.R * (number + 273.15); return
    otherwise
      error('RT_setting: unknown unit ''%s'' in ''%s'' (allowed: kJ/mol, J/mol, K, °C)', tok{2}, x);
  end
else
  v = double(x);
end
if v > 100   % a temperature in K
  v = constants.R * v;
end
