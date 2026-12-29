function NonlinDynamics(casadiFun_xdot,casadiFun_y, outputDir)

% Converts a CasADi nonlinear dynamics function into a standalone MATLAB MEX function.
%
% INPUTS:
%   casadiFun       - CasADi nonlinear dynamics function object
%   outputDir       - Directory for generated C and MEX files

arguments
    casadiFun_xdot (1,1) casadi.Function
    casadiFun_y (1,1) casadi.Function
    outputDir (1,:) char = pwd
end

%% Validate output directory
if ~isfolder(outputDir)
    mkdir(outputDir);
end

%% Obtain CasADi function name
functionName_xdot = char(casadiFun_xdot.name());
functionName_y = char(casadiFun_y.name());

% Name of generated C file
cFileName_xdot = [functionName_xdot, '.c'];
cFileName_y = [functionName_y, '.c'];
cFilePath_xdot = fullfile(outputDir, cFileName_xdot);
cFilePath_y = fullfile(outputDir, cFileName_y);

% Name of compiled MEX function
mexName_xdot = [functionName_xdot];
mexName_y = [functionName_y];

%% Compile generated C code into MATLAB MEX

codegenOptions = struct();
codegenOptions.mex = true;

% fxdot MEX function
casadiFun_xdot.generate(cFileName_xdot, codegenOptions);

mexArguments = { ...
    '-O', ...
    '-largeArrayDims', ...
    '-outdir', outputDir, ...
    '-output', mexName_xdot, ...
    cFilePath_xdot};

mex(mexArguments{:});

% fy MEX function
casadiFun_y.generate(cFileName_y, codegenOptions);

mexArguments = { ...
    '-O', ...
    '-largeArrayDims', ...
    '-outdir', outputDir, ...
    '-output', mexName_y, ...
    cFilePath_y};

mex(mexArguments{:});


% Sim MEX function
import casadi.*

n_states = casadiFun_xdot.size_in(0);
n_params = casadiFun_xdot.size_in(1);

X0 = MX.sym('X0', n_states(1));
Theta = MX.sym('Theta', n_params(1));
DT = MX.sym('dt', 1);

k1 = casadiFun_xdot(X0, Theta);
k2 = casadiFun_xdot(X0 + ((DT/2)*k1), Theta);
k3 = casadiFun_xdot(X0 + ((DT/2)*k2), Theta);
k4 = casadiFun_xdot(X0 + (DT*k3), Theta);
X = X0 + DT/6*(k1 +2*k2 +2*k3 +k4);
Y = casadiFun_y(X);

Fsim = Function('Fsim', {X0, Theta, DT}, {X, Y},char('x0','theta','dt'),char('x','y'));

opts = struct('main', true,'mex', true);
Fsim.generate('Fsim.c',opts);

mex CFLAGS='$CFLAGS -Wa,-mbig-obj' Fsim.c


end
