% Tests for concentration units in SBtab files (conversion to mM, the unit used in MNT),
% also in combination with equilibrium constants for another standard concentration

setup_test_path;
has_sbtab = exist('sbtab_version','file') > 0;

%% unit factors
assert(concentration_unit_in_mM('M') == 1000);
assert(concentration_unit_in_mM('mM') == 1);
assert(concentration_unit_in_mM('mmol/L') == 1);
assert(abs(concentration_unit_in_mM('uM') - 0.001) < 1e-15);
assert(abs(concentration_unit_in_mM('µM') - 0.001) < 1e-15);
assert(abs(concentration_unit_in_mM('nM') - 1e-6) < 1e-18);
failed = 0; try, concentration_unit_in_mM('g/l'); catch, failed = 1; end
assert(failed == 1);
assert(energy_unit_in_kJ_per_mol('kJ/mol') == 1 && energy_unit_in_kJ_per_mol('J/mol') == 0.001);
assert(abs(energy_unit_in_kJ_per_mol('kcal/mol') - 4.184) < 1e-15);
failed = 0; try, energy_unit_in_kJ_per_mol('kJ'); catch, failed = 1; end
assert(failed == 1);

if has_sbtab

  % R1: A + B -> C (m = -1)
  N = [-1; -1; 1];
  network = network_construct(N, [1], [1;2;3], {'A';'B';'C'}, {'R1'});
  d = tempname; mkdir(d);

  %% state file in M with Keq for 1 M: concentrations -> mM, Keq -> 1 mM; driving force unchanged
  f = fullfile(d, 'state_M.tsv');
  sbtab_network_state_save(network, [0.001; 0.002; 0.0005], 1, f, [], struct('verbose',0,'standard_concentration','1 M'), 2);
  txt = fileread(f);
  % the file was written in mM (c) and 1 M (Keq); rewrite the concentrations in M
  txt = strrep(txt, 'TableName=''Metabolite concentration'' Unit=''mM''', 'TableName=''Metabolite concentration'' Unit=''M''');
  fid = fopen(f, 'w'); fprintf(fid, '%s', txt); fclose(fid);
  [~, c, ~, ~, keq] = sbtab_network_state_load(f);
  assert(max(abs(c - [1; 2; 0.5])) < 1e-12);                 % file values 0.001, 0.002, 0.0005 M, returned in mM
  assert(abs(keq - 2) < 1e-12);                               % written as Keq(1 M) = 0.002, read back as Keq(1 mM) = 2

  %% unknown concentration unit gives an error
  txt2 = strrep(txt, 'Unit=''M''', 'Unit=''g/l''');
  f2 = fullfile(d, 'state_bad.tsv'); fid = fopen(f2, 'w'); fprintf(fid, '%s', txt2); fclose(fid);
  failed = 0; try, sbtab_network_state_load(f2); catch, failed = 1; end
  assert(failed == 1);

  %% writer declares the unit mM
  f3 = fullfile(d, 'state_mM.tsv');
  sbtab_network_state_save(network, [1; 2; 3], 1, f3, [], struct('verbose',0), 2);
  assert(~isempty(strfind(fileread(f3), 'Unit=''mM''')));
  [~, c3] = sbtab_network_state_load(f3);
  assert(isequal(c3, [1; 2; 3]));

  %% kinetic data: KM values in M and uM are converted to mM
  f4 = fullfile(d, 'kinetic_data.tsv');
  fid = fopen(f4, 'w');
  fprintf(fid, '!!SBtab TableID=''KineticData'' TableType=''Quantity''\n');
  fprintf(fid, '!QuantityType\t!Reaction\t!Compound\t!Value\t!Unit\n');
  fprintf(fid, 'Michaelis constant\tR1\tA\t0.002\tM\n');
  fprintf(fid, 'Michaelis constant\tR1\tB\t30\tuM\n');
  fprintf(fid, 'Michaelis constant\tR1\tC\t0.5\tmM\n');
  fclose(fid);
  parameter_prior = parameter_balancing_prior;
  [~, kd] = evalc('kinetic_data_load({''Michaelis constant''}, parameter_prior, network, f4, struct(''use_sbml_ids'',0,''use_kegg_ids'',0,''verbose'',0))');
  km = full(kd.KM.median);
  assert(abs(km(1,1) - 2) < 1e-12);
  assert(abs(km(1,2) - 0.03) < 1e-12);
  assert(abs(km(1,3) - 0.5) < 1e-12);

  %% kinetic data: values in units that cannot be converted give an error (before 2026-11-28: ignored)
  fid = fopen(f4, 'a'); fprintf(fid, 'Michaelis constant\tR1\tA\t3\tg/l\n'); fclose(fid);
  failed = 0; try, evalc('kinetic_data_load({''Michaelis constant''}, parameter_prior, network, f4, struct(''use_sbml_ids'',0,''use_kegg_ids'',0,''verbose'',0))'); catch, failed = 1; end
  assert(failed == 1);

  %% units given as !Unit columns (no table attribute Unit): converted, and reported in the output units
  f5 = fullfile(d, 'state_unit_columns.tsv');
  fid = fopen(f5, 'w');
  fprintf(fid, '!!!SBtab Document=''Model'' SBtabVersion=''1.1''\n\n');
  fprintf(fid, '!!SBtab TableID=''Reaction'' TableType=''Reaction''\n!ID\t!ReactionFormula\nR1\tA + B <=> C\n\n');
  fprintf(fid, '!!SBtab TableID=''Compound'' TableType=''Compound''\n!ID\t!Name\nA\tA\nB\tB\nC\tC\n\n');
  fprintf(fid, '!!SBtab TableID=''MetaboliteConcentration'' TableType=''Quantity''\n!QuantityType\t!Metabolite\t!Value\t!Unit\n');
  fprintf(fid, 'concentration\tA\t1000\tuM\nconcentration\tB\t2000\tuM\nconcentration\tC\t3000\tuM\n\n');
  fprintf(fid, '!!SBtab TableID=''Flux'' TableType=''Quantity''\n!QuantityType\t!Reaction\t!Value\t!Unit\n');
  fprintf(fid, 'rate of reaction\tR1\t30\tmM/min\n\n');
  fprintf(fid, '!!SBtab TableID=''ReactionGibbsFreeEnergy'' TableType=''Quantity'' Unit=''J/mol''\n!QuantityType\t!Reaction\t!Value\n');
  fprintf(fid, 'Gibbs free energy of reaction\tR1\t-5000\n');
  fclose(fid);
  txt5 = fileread(f5);
  [~, c5, v5, dmu5, ~, ~, units5] = sbtab_network_state_load(f5);
  assert(abs(dmu5 + 5) < 1e-12 && strcmp(units5.dmu, 'J/mol'));
  assert(max(abs(c5 - [1; 2; 3])) < 1e-12);
  assert(abs(v5 - 0.5) < 1e-12);
  assert(strcmp(units5.concentration, 'uM') && strcmp(units5.flux, 'mM/min'));

  %% different units within one Unit column give an error
  txt6 = strrep(txt5, sprintf('3000\tuM'), sprintf('3\tmM'));
  f6 = fullfile(d, 'state_mixed_units.tsv'); fid = fopen(f6, 'w'); fprintf(fid, '%s', txt6); fclose(fid);
  failed = 0; try, sbtab_network_state_load(f6); catch, failed = 1; end
  assert(failed == 1);

  %% logarithmic values (Scale) give an error
  f10 = fullfile(d, 'state_log.tsv'); fid = fopen(f10, 'w'); fprintf(fid, '%s', strrep(txt5, '!!SBtab TableID=''Flux'' TableType=''Quantity''', '!!SBtab TableID=''Flux'' TableType=''Quantity'' Scale=''Log10''')); fclose(fid);
  failed = 0; try, sbtab_network_state_load(f10); catch, failed = 1; end
  assert(failed == 1);

  %% unknown energy unit gives an error
  f7 = fullfile(d, 'state_bad_energy.tsv'); fid = fopen(f7, 'w'); fprintf(fid, '%s', strrep(txt5, 'Unit=''J/mol''', 'Unit=''kJ''')); fclose(fid);
  failed = 0; try, [~, ~, ~, ~] = sbtab_network_state_load(f7); catch, failed = 1; end
  assert(failed == 1);

  %% kinetic constants (sbtab_to_modular_rate_law): Unit column converted to mM, 1/s, Da; unknown unit: error
  f8 = fullfile(d, 'kinetics.tsv');
  fid = fopen(f8, 'w');
  fprintf(fid, '!!SBtab TableID=''Parameter'' TableType=''Quantity'' StandardConcentration=''1mM''\n');
  fprintf(fid, '!QuantityType\t!Reaction\t!Compound\t!Value\t!Unit\n');
  fprintf(fid, 'equilibrium constant\tR1\t\t2\tdimensionless\n');
  fprintf(fid, 'substrate catalytic rate constant\tR1\t\t600\t1/min\n');
  fprintf(fid, 'product catalytic rate constant\tR1\t\t2\t1/s\n');
  fprintf(fid, 'Michaelis constant\tR1\tA\t100\tuM\n');
  fprintf(fid, 'Michaelis constant\tR1\tB\t0.002\tM\n');
  fprintf(fid, 'Michaelis constant\tR1\tC\t3\tmM\n');
  fprintf(fid, 'concentration\t\tA\t1\tmM\nconcentration\t\tB\t1\tmM\nconcentration\t\tC\t1\tmM\n');
  fprintf(fid, 'protein molecular mass\tR1\t\t50\tkDa\n');
  fclose(fid);
  [~, kin] = evalc('sbtab_to_modular_rate_law(network, f8, struct(''use_sbml_ids'',0))');
  assert(abs(kin.Kcatf - 10) < 1e-12 && abs(kin.Kcatr - 2) < 1e-12);
  assert(max(abs(full(kin.KM(1,:)) - [0.1, 2, 3])) < 1e-12);
  txt8 = fileread(f8);
  f9 = fullfile(d, 'kinetics_bad.tsv'); fid = fopen(f9, 'w'); fprintf(fid, '%s', strrep(txt8, sprintf('600\t1/min'), sprintf('600\tper fortnight'))); fclose(fid);
  failed = 0; try, evalc('sbtab_to_modular_rate_law(network, f9, struct(''use_sbml_ids'',0))'); catch, failed = 1; end
  assert(failed == 1);

  rmdir(d, 's');
end

disp('test_concentration_units: all tests passed');
