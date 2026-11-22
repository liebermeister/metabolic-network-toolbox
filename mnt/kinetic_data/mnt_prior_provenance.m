function [prior_table, provenance] = mnt_prior_provenance(prior_input)

% MNT_PRIOR_PROVENANCE Copy of a prior table and attributes that identify it (for result files)
%
% [prior_table, provenance] = mnt_prior_provenance(prior_input)
%
% Results of parameter balancing and model balancing depend on the prior table. To make them
% reproducible, result files contain a copy of the prior table (as a table 'PriorTable') and
% attributes that identify it (see parameter_balancing and mb_save_results).
%
% Input
%   prior_input   prior table: file name, SBtab table object, or SBtab document object
%                 (empty: default prior table, see mnt_prior_file)
%
% Output
%   prior_table   SBtab table object (TableID 'PriorTable', TableType 'QuantityInfo')
%   provenance    struct with fields (to be used as table attributes; empty strings if unknown)
%     .PriorTable          file name of the prior table (without folder). If the file is a symbolic
%                          link (e.g. mb_prior.tsv -> mb_prior_2026-11.tsv), the name of the real file
%     .PriorTableVersion   table attribute Version of the prior table (e.g. '2026-11')
%     .PriorTableChecksum  'sha256:<64 hex digits>': SHA-256 checksum of the bytes of the prior file
%                          (if given as a file; empty if the prior table is given as an SBtab object)
%
% The checksum is computed automatically whenever parameter_balancing or model balancing
% (mb_save_results) write a result file. It identifies the exact prior file: two results with
% the same checksum used the same prior table. It refers to the file content byte by byte, so
% any change of the file (also of comment lines, line endings, or formatting) changes the
% checksum, while the copy of the prior table in the result file (table 'PriorTable') can be
% used to compare values. To check a prior file by hand:  sha256sum <prior file>  (Linux),
% shasum -a 256 <prior file>  (macOS); compare with the part after 'sha256:'.
%
% See also parameter_balancing_prior, mnt_prior_file

eval(default('prior_input','[]'));
if isempty(prior_input), prior_input = mnt_prior_file; end

provenance = struct('PriorTable', '', 'PriorTableVersion', '', 'PriorTableChecksum', '');

if ischar(prior_input)
  prior_table = sbtab_table_load(prior_input);
  % name of the real file (symbolic links resolved)
  real_file = char(java.io.File(expand_home(prior_input)).getCanonicalPath());
  [~, name, ext] = fileparts(real_file);
  provenance.PriorTable = [name ext];
  provenance.PriorTableChecksum = ['sha256:' file_sha256(prior_input)];
else
  prior_table = sbtab_table_from_input(prior_input, {'PriorTable','Prior'}, 'QuantityInfo');
end

attributes = sbtab_table_get_attributes(prior_table);
if isfield(attributes, 'Version'), provenance.PriorTableVersion = attributes.Version; end

% the copy gets the TableID 'PriorTable' (older prior tables have other TableIDs)
prior_table = sbtab_table_add_attribute(prior_table, 'TableID', 'PriorTable');


% ------------------------------------------------------------------

function h = file_sha256(filename)

fid = fopen(filename, 'r');
bytes = fread(fid, inf, '*uint8');
fclose(fid);
md = java.security.MessageDigest.getInstance('SHA-256');
digest = typecast(md.digest(bytes), 'uint8');
h = lower(reshape(dec2hex(digest, 2)', 1, []));


% ------------------------------------------------------------------

function f = expand_home(f)

if strncmp(f, '~', 1), f = [char(java.lang.System.getProperty('user.home')) f(2:end)]; end
% relative file names refer to the Matlab working directory (not to the one of Java)
if ~java.io.File(f).isAbsolute(), f = fullfile(pwd, f); end
