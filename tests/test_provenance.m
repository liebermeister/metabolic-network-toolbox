function tests = test_provenance

% Tests for provenance_record (mnt/toolkit/provenance); if the command modeling-toolkit (Python) is
% installed, also for "modeling-toolkit provenance check / trace / order" on the files written

setup_test_path();
tests = functiontests(localfunctions);


function test_rows_and_toolkit(testCase)

d = tempname; mkdir(d); mkdir(fullfile(d, 'data')); mkdir(fullfile(d, 'model')); mkdir(fullfile(d, 'code'));
cleanup = onCleanup(@() rmdir(d, 's'));
files = {fullfile(d, 'data', 'raw.xlsx'), fullfile(d, 'code', 'build.m'), fullfile(d, 'model', 'Model.tsv'), ...
         fullfile(d, 'model', 'Model.mat'), fullfile(d, 'model', 'Final.tsv')};
for it = 1:length(files), fid = fopen(files{it}, 'w'); fprintf(fid, 'x'); fclose(fid); end

% rows are written with relative paths, and replaced for the same files
provenance_record(fullfile(d, 'data', 'raw.xlsx'), '', [], struct('kind', 'original', 'source', 'Smith et al. (2015), supplement S2'));
model_files = {fullfile(d, 'model', 'Model.tsv'), fullfile(d, 'model', 'Model.mat')};
provenance_record(model_files, fullfile(d, 'code', 'build.m'), {fullfile(d, 'data', 'raw.xlsx'), '[mnt]/mnt/annotation/bigg-kegg-mapping.tsv'}, ...
                  struct('comment', 'first'));
provenance_record(model_files, fullfile(d, 'code', 'build.m'), {fullfile(d, 'data', 'raw.xlsx'), '[mnt]/mnt/annotation/bigg-kegg-mapping.tsv'}, ...
                  struct('comment', 'second', 'arguments', 'variant = ''standard'''));
provenance_record(fullfile(d, 'model', 'Final.tsv'), fullfile(d, 'code', 'build.m'), {fullfile(d, 'model', 'Model.tsv')});
t = fileread(fullfile(d, 'model', 'PROVENANCE.tsv'));
verifyTrue(testCase, contains(t, sprintf('Model.tsv; Model.mat\tgenerated\t../code/build.m (variant = ''standard'')\t../data/raw.xlsx; [mnt]/mnt/annotation/bigg-kegg-mapping.tsv')));
verifyTrue(testCase, ~contains(t, 'first') && contains(t, 'second'));
verifyEqual(testCase, numel(strfind(t, 'Model.tsv; Model.mat')), 1);
verifyTrue(testCase, contains(t, 'TableType=''Provenance'''));
t = fileread(fullfile(d, 'data', 'PROVENANCE.tsv'));
verifyTrue(testCase, contains(t, sprintf('raw.xlsx\toriginal\t\t\tSmith et al. (2015), supplement S2')));
verifyError(testCase, @() provenance_record(fullfile(d, 'data', 'raw.xlsx'), '', [], struct('kind', 'unknown')), ?MException);

% modeling-toolkit provenance (only if the command is installed)
[status, ~] = system('modeling-toolkit --version');
if status ~= 0
  disp('modeling-toolkit not found: command line checks skipped');
  return
end
[status, out] = system(sprintf('modeling-toolkit provenance check "%s"', d));
verifyEqual(testCase, status, 0, out);
[~, out] = system(sprintf('cd "%s" && modeling-toolkit provenance trace model/Final.tsv', d));
verifyTrue(testCase, contains(out, 'data/raw.xlsx  [original') && contains(out, 'source: Smith et al.'), out);
[~, out] = system(sprintf('cd "%s" && modeling-toolkit provenance order model', d));
verifyTrue(testCase, contains(out, '1. code/build.m'), out);
fclose(fopen(fullfile(d, 'model', 'Other.tsv'), 'w'));
[status, out] = system(sprintf('modeling-toolkit provenance check "%s"', d));
verifyTrue(testCase, status == 1 && contains(out, 'no provenance: model/Other.tsv'), out);
