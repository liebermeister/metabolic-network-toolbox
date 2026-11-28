% Tests for protons in standard concentration conversions (network_find_protons,
% network_find_water_and_protons) and for the user setting of RT (RT, RT_setting)

setup_test_path;

%% protons are recognised by ID (BiGG style), name and KEGG ID; a bare "H" is no proton
network = network_construct(zeros(6,1), 1, [], {'A';'h_c';'M_h_e';'H';'Hplus';'H2O'}, {'R1'});
network.metabolite_names  = {'A';'proton';'proton';'H';'H+';'water'};
network.metabolite_KEGGID = {'';'';'';'';'C00080';'C00001'};
assert(isequal(network_find_protons(network), [2; 3; 5]));
evalc('ind = network_find_water_and_protons(network);');
assert(isequal(ind, [2; 3; 5; 6]));

%% water and protons are not counted when Keq is converted between standard concentrations
% R1: A + H+ -> B + H2O: m = 0 (before 2026-11-23, only water was excluded: m = -1)
N = [-1; -1; 1; 1];
network = network_construct(N, 1, [], {'A';'H+';'B';'H2O'}, {'R1'});
network.metabolite_KEGGID = {'';'C00080';'';'C00001'};
assert(standard_concentration_convert(5, 'Keq', network, '1 mM', '1 M') == 5);
assert(abs(standard_concentration_convert(-3, 'dmu0', network, '1 mM', '1 M') + 3) < 1e-12);
mu0 = standard_concentration_convert([1; 1; 1; 1], 'mu0', network, '1 mM', '1 M');
assert(mu0(2) == 1 && mu0(4) == 1 && mu0(1) ~= 1);

%% RT: R as in the Python tools; user setting; temperatures
c = ncsp_constants;
assert(c.R == 0.0083144626);
RT_setting([]);
[v, is_default] = RT_setting;
assert(is_default && abs(v - 0.0083144626 * 298.15) < 1e-15 && RT == v);
assert(abs(RT(310.15) - 0.0083144626 * 310.15) < 1e-15);
RT_setting(2.5);
assert(RT == 2.5 && RT(298.15) ~= 2.5);
RT_setting('310.15 K');
assert(abs(RT - 0.0083144626 * 310.15) < 1e-15);
RT_setting(310.15);
assert(abs(RT - 0.0083144626 * 310.15) < 1e-15);
RT_setting('37 °C');
assert(abs(RT - 0.0083144626 * 310.15) < 1e-12);
RT_setting('2480 J/mol');
assert(abs(RT - 2.48) < 1e-12);
RT_setting('2.48 kJ/mol');
assert(abs(RT - 2.48) < 1e-12);
failed = 0; try, RT_setting('2.48 kcal/mol'); catch, failed = 1; end
assert(failed == 1);
failed = 0; try, RT_setting('warm'); catch, failed = 1; end
assert(failed == 1);
RT_setting(310.15);
% conversions use the setting
L = log(1000);
network2 = network_construct([-1; 1; 1], 1, [], {'A';'B';'C'}, {'R1'});   % A -> B + C: m = 1
% dmu0(1 mM) = dmu0(1 M) - RT * m * ln(1000), with RT from the setting (here: 310.15 K)
assert(abs(standard_concentration_convert(0, 'dmu0', network2, '1 M', '1 mM') + 0.0083144626 * 310.15 * L) < 1e-12);
RT_setting([]);
assert(RT == 0.0083144626 * 298.15);
