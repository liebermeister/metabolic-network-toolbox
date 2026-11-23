% Utility functions of the Metabolic Network Toolbox
%
%   RT                   - RT in kJ/mol (R * temperature, or the user setting RT_setting)
%   RT_setting           - User setting of RT (e.g. from a workflow Config table)
%   bio_uid_string    - Uids describe a biochemical quantity by a matlab structure
%   invent_uids       - If metabolite or reaction IDs are missing, build them from metabolite names and reaction formulae
%   mnt_basedir       - Main folder of the Metabolic Network Toolbox
%   mnt_dependencies  - Check whether the packages used by the toolbox are installed
%   mnt_version       - Version number of the Metabolic Network Toolbox (string, like '1.2.3')
%   ncsp_constants
%   replace_small_std - Substitute standard deviations below 'qquantile' by value at 'qquantile'
