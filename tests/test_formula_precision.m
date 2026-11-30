function tests = test_formula_precision
% Non-integer stoichiometric coefficients keep their precision in reaction formulae (network_print_formulae;
% before 2026-11-30 they were written with 2 decimals, e.g. '0.00' for 0.0042)
tests = functiontests(localfunctions);
end

function test_print_and_parse(testCase)
n.N = sparse([-1 -0.0042132; 2 76.22345678; 0 -1]);
n.actions = {'r1'; 'r2'}; n.metabolites = {'a'; 'b'; 'c'};
f = network_print_formulae(n);
verifyEqual(testCase, f{2}, '0.0042132 a + c <=> 76.22346 b');
n2 = network_build_from_sum_formulae_list(f);
[~, im] = ismember(n.metabolites, n2.metabolites);
verifyEqual(testCase, full(n2.N(im, :)), full(n.N), 'RelTol', 1e-6);
end
