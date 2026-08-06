classdef usysfitOptions
	% USYSFITOPTIONS Create options set for the usysfit command.
	%
	% opt = USYSFITOPTIONS returns the default options for the usysfit
	% command.
	% opt = USYSFITOPTIONS('Option1', value1, 'Option2', value2, ...)
	% sets the given options.
	%
	% Options:
	%   Display: Print the fit error summary (default: true).
	%   Ssbal: Balance the state-space arrays with ssbal before fitting
	%   (default: false).
	%   Balreal: Transform the arrays to a balanced realization computed
	%   at the central grid point (default: false).
	%   Prescale: Scale the arrays with prescale factors computed at the
	%   central grid point (default: false).
	%   ReduceUnc: Compute a reduced uncertain representation using the
	%   GSS library (default: true).
	%   Unames: Cell array of uncertain parameter names overriding the
	%   names from SamplingGrid (default: {}).
	%
	% See also usysfit
properties
	Display = true;
	Balreal = false;
	Prescale = false;
	Ssbal = false;
	ReduceUnc = true;
	Unames = {};
end

methods
	function obj = usysfitOptions(varargin)
		if mod(numel(varargin), 2) ~= 0
			error('usysfit:oddOptionArgs', ...
				'Options must be given as name-value pairs.');
		end
		for cnt = 1 : 2 : numel(varargin)
			opt_name = varargin{cnt};
			try
				obj.(opt_name) = varargin{cnt + 1};
			catch er
				if strcmp(er.identifier, 'MATLAB:noPublicFieldForClass')
					error('usysfit:unknownOption', ...
						'Unknown option "%s" for the command "usysfit".', opt_name);
				else
					throw(er);
				end
			end
		end
	end
end
end
