function test_units(name)
	% TEST_UNITS Fast unit tests for usysfit (< ~4 min, no parallel pool).
	%
	% Usage:
	%   test_units          run all tests
	%   test_units('test_example_parity')   run one test
	tests = {@test_example_parity, @test_reduce_equivalence, @test_reduce_off, ...
		@test_ssbal_active, @test_conditioning_chain, @test_nogrid_info, ...
		@test_options_errors, @test_display_silent, @test_samplinggrid_names, ...
		@test_lsfitmx_2arg};
	if nargin > 0
		tests = tests(cellfun(@(t)(strcmp(func2str(t), name)), tests));
		if isempty(tests)
			error('test_units:unknownTest', 'No test named %s.', name);
		end
	end
	n_pass = 0;
	for kk = 1 : numel(tests)
		tname = func2str(tests{kk});
		try
			tests{kk}();
			fprintf('PASS %s\n', tname);
			n_pass = n_pass + 1;
		catch er
			fprintf('FAIL %s: %s\n', tname, er.message);
		end
	end
	fprintf('%d/%d unit tests passed.\n', n_pass, numel(tests));
	if n_pass < numel(tests)
		error('test_units:failed', 'Unit tests failed.');
	end
end

function sys = load_example()
	d = load('usysfit_example.mat');
	sys = d.sys_grid;
end

function sys = load_example_small()
	% subsampled grid (3 x 2 x 3 x 3) for fast tests
	sys = load_example();
	sys = sys(:, :, 1 : 3, 1 : 2, :, 1 : 3);
end

function base = base5()
	base = {@(del)(1), @(del)(del(1)), @(del)(del(2)), @(del)(del(3)), @(del)(del(4))};
end

function test_example_parity()
	% Fit quality on the full example grid must match the values measured
	% before any change (guards the least-squares solver change).
	sys = load_example();
	opt = usysfitOptions('Display', false);
	[~, info1] = usysfit(sys, {@(del)(1)}, opt);
	assert(abs(info1.a.sqsum_rel - 0.2059) < 2e-3, ...
		'base={1} rel-a-err %.4f, expected ~0.2059', info1.a.sqsum_rel);
	[~, info5] = usysfit(sys, base5(), opt);
	expected = [0.03663, 0.01851, 0.03782, 0.04173];
	got = [info5.a.sqsum_rel, info5.b.sqsum_rel, info5.c.sqsum_rel, info5.d.sqsum_rel];
	assert(all(abs(got - expected) < 2e-3), ...
		'base5 rel errs [%s], expected ~[%s]', num2str(got, '%.4f '), ...
		num2str(expected, '%.4f '));
end

function test_reduce_equivalence()
	% The reduced representation must agree with the unreduced one, and
	% must not use more parameter occurrences.
	sys = load_example_small();
	[usys_r, info_r] = usysfit(sys, base5(), usysfitOptions('Display', false));
	[usys_u, ~] = usysfit(sys, base5(), ...
		usysfitOptions('Display', false, 'ReduceUnc', false));
	rng(0);
	for tt = 1 : 5
		vals = struct;
		dv = 2 * rand(4, 1) - 1;
		for kk = 1 : 4
			vals.(sprintf('del_%d', kk)) = dv(kk);
		end
		Ar = usubs(usys_r.A, vals);
		Au = usubs(usys_u.A, vals);
		assert(norm(Ar - Au, 'fro') < 1e-6 * max([1, norm(Au, 'fro')]), ...
			'reduced/unreduced A mismatch %.3g at sample %d', norm(Ar - Au, 'fro'), tt);
	end
	% reduction quality is a per-matrix contract: the reduction operates
	% on the A/B/C/D umats individually (the assembled uss additionally
	% simplifies the unreduced fit during ss(), so comparing assembled
	% totals is not meaningful)
	for mn = {'a', 'b', 'c', 'd'}
		mr = info_r.ssred.(mn{1});
		mu = info_r.ss.(mn{1});
		[~, ~, blk_r] = lftdata(mr);
		[~, ~, blk_u] = lftdata(mu);
		assert(sum([blk_r.Occurrences]) <= sum([blk_u.Occurrences]), ...
			'reduction increased occurrences for %s (%d > %d)', mn{1}, ...
			sum([blk_r.Occurrences]), sum([blk_u.Occurrences]));
	end
end

function test_reduce_off()
	% ReduceUnc=false must skip the reduction entirely.
	sys = load_example_small();
	[usys, info] = usysfit(sys, {@(del)(1)}, ...
		usysfitOptions('Display', false, 'ReduceUnc', false));
	assert(isa(usys, 'uss') || isa(usys, 'ss'), 'unexpected class %s', class(usys));
	assert(isempty(info.ssred.a), 'info.ssred.a must be empty when ReduceUnc=false');
end

function test_ssbal_active()
	% Ssbal=true alone must actually change the realization (it used to be
	% silently skipped by the early return in numcond). The example data
	% is already balanced, so the array is deliberately mis-scaled first.
	sys = load_example_small();
	T = diag(logspace(0, 4, order(sys(:, :, 1, 1, 1, 1))));
	sys = ss2ss(sys, T);
	opt0 = usysfitOptions('Display', false);
	opts = usysfitOptions('Display', false, 'Ssbal', true);
	[u0, ~] = usysfit(sys, {@(del)(1)}, opt0);
	[us, ~] = usysfit(sys, {@(del)(1)}, opts);
	d = norm(u0.NominalValue.a - us.NominalValue.a, 'fro');
	assert(d > 1e-8, 'Ssbal=true produced a bit-identical realization (silently skipped)');
end

function test_conditioning_chain()
	% Each conditioning option must be active: on a mis-scaled array it
	% must change the realization relative to no conditioning. (Chain
	% composition itself is not black-box detectable — balreal is
	% canonical and absorbs preceding transforms, and any invertible
	% transform yields a valid realization — so applying the computed
	% transform to sys_cond rather than sys is verified by inspection.)
	sys = load_example_small();
	T = diag(logspace(0, 4, order(sys(:, :, 1, 1, 1, 1))));
	sys = ss2ss(sys, T);
	base = {@(del)(1)};
	[u0, ~] = usysfit(sys, base, usysfitOptions('Display', false));
	[ub, ~] = usysfit(sys, base, usysfitOptions('Display', false, 'Balreal', true));
	[up, ~] = usysfit(sys, base, usysfitOptions('Display', false, 'Prescale', true));
	db = norm(u0.NominalValue.a - ub.NominalValue.a, 'fro');
	dp = norm(u0.NominalValue.a - up.NominalValue.a, 'fro');
	assert(db > 1e-8, 'Balreal=true left the realization unchanged (inactive)');
	assert(dp > 1e-8, 'Prescale=true left the realization unchanged (inactive)');
end

function test_nogrid_info()
	% Two-output call on a system without a parameter grid must not crash.
	[u0, i0] = usysfit(ss(-1, 1, 1, 0), {@(del)(1)});
	assert(isa(u0, 'uss'), 'expected uss, got %s', class(u0));
	assert(isstruct(i0), 'info must be a struct');
end

function test_options_errors()
	% Unknown options and odd argument counts must error with identifiers.
	er = [];
	try
		usysfitOptions('NoSuchOption', 5);
	catch er
	end
	assert(~isempty(er) && strcmp(er.identifier, 'usysfit:unknownOption'), ...
		'expected usysfit:unknownOption, got %s', local_errid(er));
	er = [];
	try
		usysfitOptions('Display');
	catch er
	end
	assert(~isempty(er) && strcmp(er.identifier, 'usysfit:oddOptionArgs'), ...
		'expected usysfit:oddOptionArgs, got %s', local_errid(er));
end

function test_display_silent()
	% Display=false must produce no output at all.
	sys = load_example_small();
	out = evalc(['usysfit(sys, {@(del)(1)}, ', ...
		'usysfitOptions(''Display'', false));']);
	assert(isempty(strtrim(out)), 'Display=false printed: "%s"', strtrim(out));
end

function test_samplinggrid_names()
	% Parameter names must come from sys.SamplingGrid when opt.Unames does
	% not cover them (as the help has always promised).
	sys = load_example_small();
	sg = sys.SamplingGrid;
	old = fieldnames(sg);
	sg2 = struct;
	newnames = {'ka', 'kb', 'kc', 'kd'};
	for kk = 1 : numel(old)
		sg2.(newnames{kk}) = sg.(old{kk});
	end
	sys.SamplingGrid = sg2;
	[usys, ~] = usysfit(sys, base5(), usysfitOptions('Display', false));
	un = fieldnames(usys.Uncertainty);
	assert(isequal(sort(un(:)), sort(newnames(:))), ...
		'expected names from SamplingGrid {%s}, got {%s}', ...
		strjoin(newnames, ','), strjoin(un', ','));
	% a basis that ignores some parameters must still work (the fitted
	% model then simply lacks those blocks)
	[usys1, ~] = usysfit(sys, {@(del)(1), @(del)(del(1))}, ...
		usysfitOptions('Display', false));
	un1 = fieldnames(usys1.Uncertainty);
	assert(isequal(un1, {'ka'}), 'expected only ka, got {%s}', strjoin(un1', ','));
	% explicit Unames still wins
	[usys2, ~] = usysfit(sys, base5(), usysfitOptions('Display', false, ...
		'Unames', {'p1', 'p2', 'p3', 'p4'}));
	un2 = fieldnames(usys2.Uncertainty);
	assert(all(ismember(un2, {'p1', 'p2', 'p3', 'p4'})), ...
		'Unames override lost, got {%s}', strjoin(un2', ','));
end

function test_lsfitmx_2arg()
	% The documented 2-argument call (default degree-0 basis) must work.
	A = cat(3, [1, 2; 3, 4], [3, 4; 5, 6]);
	rho = [-1, 1];
	coeffs = lsfitmx(A, rho);
	assert(size(coeffs, 3) == 1, 'expected a single coefficient matrix');
	assert(norm(coeffs(:, :, 1) - mean(A, 3), 'fro') < 1e-10, ...
		'degree-0 fit must equal the sample mean');
end

function id = local_errid(er)
	if isempty(er)
		id = '(no error)';
	else
		id = sprintf('%s: %s', er.identifier, er.message);
	end
end
