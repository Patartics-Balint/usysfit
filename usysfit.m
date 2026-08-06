function [usys, info] = usysfit(sys, base, opt)
	%USYSFIT Construct uncertain model from state-space array
	%Usage
	%  usys = USYSFIT(sys, base)
	%  usys = USYSFIT(sys, base, opt)
	%Inputs:
	%  sys: State-space array. The parameter grid is assumed to be uniform
	%  and normalized to [-1, 1] in every grid dimension; the values stored
	%  in sys.SamplingGrid are not used, only the field names.
	%  base: Cell array of function pointers of the form @(del)(...). The
	%  argument 'del' is assumed to be a vector of parameter values. The
	%  functions must be rational in del (built from +, -, *, /, ^). The
	%  state-space matrices of usys are of the form A = A_1 * base{1} + A_2 *
	%  base{2} + ...
	%  opt: Option set created by usysfitOptions.
	%Outputs:
	%  usys: uss with parametric uncertainty. The names of the uncertain
	%  parameters are taken from opt.Unames if given, otherwise from the
	%  field names of sys.SamplingGrid, otherwise del_k is used.
	%Example:
	% Load the example system.
	% 	load('usysfit_example.mat');
	% 	sys.SamplingGrid
	% 		ans = 
	% 		struct with fields:
	% 			del_1: [7×5×3×9 double]
	% 			del_2: [7×5×3×9 double]
	% 			del_3: [7×5×3×9 double]
	% 			del_4: [7×5×3×9 double]
	%
	% Fit an uncertain system using 1 as the only basis function.
	% 	base = {@(del)(1)};
	% 	usys = usysfit(sys_grid, base)
	% 	usys =
	% 		Uncertain continuous-time state-space model with 2 outputs, 3 inputs,
	%			10 states, and no uncertain blocks.
	%
	% To improve accuracy, add del_1, del_2, del_3, and del_4 to the basis functions.
	% 	base = {@(del)(1), @(del)(del(1)), @(del)(del(2)), @(del)(del(3)), @(del)(del(4))};
	% 	usys = usysfit(sys_grid, base)
	% 	usys = 
	% 		Uncertain continuous-time state-space model with 2 outputs, 3 inputs, 10 states.
	% 		The model uncertainty consists of the following blocks:
	% 		del_1: Uncertain real, nominal = 0, range = [-1,1], 11 occurrences
	% 		del_2: Uncertain real, nominal = 0, range = [-1,1], 10 occurrences
	% 		del_3: Uncertain real, nominal = 0, range = [-1,1], 11 occurrences
	% 		del_4: Uncertain real, nominal = 0, range = [-1,1], 11 occurrences
	%
	% See also usysfitOptions
	if nargin < 3
		opt = usysfitOptions;
	end
	sgnames = fieldnames(sys.SamplingGrid);
	rawdims = size(sys);
	rawdims = rawdims(3 : end);
	if any(rawdims == 1)
		warning('usysfit:singletonGridDims', ...
			['Grid dimensions with a single point are dropped; the ', ...
			'corresponding parameters do not appear in the result.']);
	end
	if numel(sgnames) == numel(rawdims)
		sgnames = sgnames(rawdims ~= 1);
	else
		sgnames = {};
	end
	sys = squeeze(sys);
	dims = size(sys);
	dims = dims(3 : end);
	if isempty(dims)
		usys = uss(sys);
		info = struct('note', 'no parameter grid; plain uss returned');
		return;
	end
	unames = {};
	uvars = {};
	dels = {};
	delgrids = cell(1, numel(dims));
	for kk = 1 : numel(dims)
		if numel(opt.Unames) >= kk
			uname = opt.Unames{kk};
		elseif numel(sgnames) == numel(dims)
			uname = sgnames{kk};
		else
			uname = sprintf('del_%d', kk);
		end
		unames{kk} = uname;
		uvars{kk} = ureal(uname, 0);
		dels{kk} = linspace(-1, 1, dims(kk));
	end
	uvars = [uvars{:}]';
	[delgrids{:}] = ndgrid(dels{:});
	if numel(dims) == 1 || numel(dims) == 2
		dims2permute = [2, 1];
	else
		dims2permute = flip(1 : numel(dims));
	end
	tran = @(ar)(permute(ar, dims2permute));
	delgrids = cellfun(tran, delgrids, 'UniformOutput', false);
	del = cellfun(@(c)(c(:)), delgrids, 'UniformOutput', false);
	del = [del{:}]';
	
	sys = numcond(sys, opt);
	
	fit = @(m_grid)(fit_matrix(m_grid, del, uvars, unames, base, opt.ReduceUnc));
	[uared, ua] = fit(sys.a);
	[ubred, ub] = fit(sys.b);
	[ucred, uc] = fit(sys.c);
	[udred, ud] = fit(sys.d);
	info = struct;
	info.ss.a = ua;
	info.ss.b = ub;
	info.ss.c = uc;
	info.ss.d = ud;
	info.ssred.a = uared;
	info.ssred.b = ubred;
	info.ssred.c = ucred;
	info.ssred.d = udred;
	if opt.ReduceUnc
		usys = ss(uared, ubred, ucred, udred);
	else
		usys = ss(ua, ub, uc, ud);
	end
	usys.y = sys.y;
	usys.u = sys.u;
	
	info = check_result(sys, usys, unames, info, opt);
end

function sys_cond = numcond(sys, opt)
	if ~opt.Balreal && ~opt.Prescale && ~opt.Ssbal
		sys_cond = sys;
		return;
	end
	s = size(sys);
	ind_ref = cell(1, numel(s));
	ind_ref(1 : 2) = {':'};
	ind_ref(3 : end) = arrayfun(@(m)(num2cell(m)), ceil(s(3 : end) / 2));
	sys_cond = sys;
	% iteration variable
	ndim = ndims(sys) - 2;
	indmax = size(sys);
	indmax = indmax(3 : end);
	
	% ssbal
	if opt.Ssbal
		sys_cond = ssbal(sys_cond);
	end
	
	% balreal
	if opt.Balreal
		[~, ~, Tbal] = balreal(sys_cond(ind_ref{:}));
		ind = num2cell(ones(1, ndim));
		done = false;
		while ~done
			sys_cond(:, :, ind{:}) = ss2ss(sys_cond(:, :, ind{:}), Tbal);
			done = true;
			for kk = 1 : ndim
				ind{kk} = ind{kk} + 1;
				if ind{kk} <= indmax(kk)
					done = false;
					break;
				end
				ind{kk} = 1;
			end
		end
	end
	
	% prescale
	if opt.Prescale
		[~, info] = prescale(sys_cond(ind_ref{:}));
		Tleft = diag(info.SL);
		Tright = diag(info.SR);
		ind = num2cell(ones(1, ndim));
		done = false;
		while ~done
			[a, b, c, d] = ssdata(sys_cond(:, :, ind{:}));
			sys_cond(:, :, ind{:}) = ss(Tleft * a * Tright, Tleft * b, c * Tright, d);
			done = true;
			for kk = 1 : ndim
				ind{kk} = ind{kk} + 1;
				if ind{kk} <= indmax(kk)
					done = false;
					break;
				end
				ind{kk} = 1;
			end
		end
	end
end

function info = check_result(sys, usys, unames, info, opt)
	% Reconstruct the fitted model over the full parameter grid with a
	% single usubs call. Parameters that do not appear in the fitted model
	% (e.g. when no basis function uses them) are simply not substituted;
	% the full-dimensional value grids keep the array dimensions aligned
	% with those of sys.
	present = {};
	if isa(usys, 'uss')
		present = fieldnames(usys.Uncertainty);
	end
	gridsize = size(sys);
	gridsize = gridsize(3 : end);
	dels = arrayfun(@(n)(linspace(-1, 1, n)), gridsize, 'UniformOutput', false);
	grids = cell(1, numel(gridsize));
	if ~isempty(gridsize)
		[grids{:}] = ndgrid(dels{:});
	end
	subsargs = {};
	for kk = 1 : numel(unames)
		if ismember(unames{kk}, present)
			subsargs = [subsargs, {unames{kk}, grids{kk}}]; %#ok<AGROW>
		end
	end
	if isempty(subsargs)
		sys_fit = usys;
	else
		sys_fit = usubs(usys, subsargs{:});
	end
	mnames = {'a', 'b', 'c', 'd'};
	sqsum = inf(4, 1);
	sqsum_rel = inf(4, 1);
	for kk = 1 : numel(mnames)
		m = sys.(mnames{kk});
		m_fit = sys_fit.(mnames{kk});
		if ~isempty(m)
			m_err = m - m_fit;
			sqsum(kk) = norm(m_err(:));
			sqsum_rel(kk) = sqsum(kk) / norm(m(:));
		else
			sqsum(kk) = 0;
			sqsum_rel(kk) = 0;
		end
	end
	% check dc gains
	dc = dcgain(sys);
	dc_fit = dcgain(sys_fit);
	dc_err = abs(dc - dc_fit);
	sqsum(end + 1) = norm(dc_err(:));
	sqsum_rel(end + 1) = sqsum(end) / norm(dc(:));
	mnames = [mnames, 'dc'];
	if opt.Display
		fprintf('squared sum errors\n');
		fprintf('matrix\tabs.\t\trel.\n');
	end
	for kk = 1 : numel(mnames)
		info.(mnames{kk}).sqsum = sqsum(kk);
		info.(mnames{kk}).sqsum_rel = sqsum_rel(kk);
		if opt.Display
			fprintf('%s\t\t%.4f\t', mnames{kk}, sqsum(kk));
			if sqsum(kk) < 100
				fprintf('\t');
			end
			fprintf('%.4f\n', sqsum_rel(kk));
		end
	end
end

function [m_unc_red, m_unc] = fit_matrix(m, del, uvars, unames, base, reduce)
	if isempty(m)
		m_unc_red = [];
		m_unc = [];
		return;
	end
	straighten = @(m)(reshape(permute(m, [1, 2, flip(3 : numel(size(m)))]),...
		size(m, 1), size(m, 2), []));
	% fit
	m_grid = straighten(m);
	[coeffs, eval_fit] = lsfitmx(m_grid, del, base);
	m_unc = eval_fit(coeffs, uvars, base);
	if ~reduce
		m_unc_red = [];
		return;
	end
	% reduced representation via the GSS library: build the affine
	% expression from gss atoms (order reduction runs automatically on
	% every operation); the final explicit mingss covers the case where
	% automatic reduction was disabled globally with setred
	unc_gss = cell(numel(unames), 1);
	for kk = 1 : numel(unames)
		unc_gss{kk} = gss(unames{kk}, 0, [-1, 1]);
	end
	delvec = vertcat(unc_gss{:});
	mats = num2cell(coeffs, [1, 2]);
	m_gss = [];
	for kb = 1 : numel(base)
		term = mats{kb} * base{kb}(delvec);
		if isempty(m_gss)
			m_gss = term;
		else
			m_gss = m_gss + term;
		end
	end
	if isa(m_gss, 'gss')
		m_gss = mingss(m_gss);
		u = gss2uss(m_gss, 0);
		m_unc_red = umat(u.d);
	else % all basis functions are constant; the result is a plain matrix
		m_unc_red = umat(m_gss);
	end
end