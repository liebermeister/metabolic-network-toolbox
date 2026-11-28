% Provenance of model and data files (PROVENANCE.tsv)
%
% Each folder with model or data files can contain a file PROVENANCE.tsv (SBtab table, TableType 'Provenance')
% with one row per file or group of files:
%
%   !File     file names relative to the folder, separated by ';' (wildcards * and ? allowed)
%   !Kind     original | manual | generated | copy | archived
%   !MadeBy   script that wrote the files, optionally with arguments: build.m (variant = 'standard')
%   !Inputs   input files, separated by ';' ([package]/path for files of other packages, e.g. [mnt]/mnt/...)
%   !Source   origin of original files;  !Date  YYYY-MM-DD;  !Comment  free text
%
% Build scripts record their outputs with provenance_record (after each save); original and manual
% files are documented by hand. Check all files, trace a file down to the original data, and list
% the scripts in the order to run them with the Python command line tool of the SBtab toolkit:
%
%   modeling-toolkit provenance check DIR  |  trace FILE  |  order DIR     (option --root mnt=PATH)
%
% Full description with examples: SBtab specification (1.1, 1.2), section "The SBtab toolkit",
% subsection "Provenance".
%
% Functions
%   provenance_record  - add or replace a row in the PROVENANCE.tsv of the files' folder
