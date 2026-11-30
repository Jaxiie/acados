%
% Copyright 2019 Gianluca Frison, Dimitris Kouzoupis, Robin Verschueren,
% Andrea Zanelli, Niels van Duijkeren, Jonathan Frey, Tommaso Sartor,
% Branimir Novoselnik, Rien Quirynen, Rezart Qelibari, Dang Doan,
% Jonas Koenemann, Yutao Chen, Tobias Schöls, Jonas Schlagenhauf, Moritz Diehl
%
% This file is part of acados.
%
% The 2-Clause BSD License
%
% Redistribution and use in source and binary forms, with or without
% modification, are permitted provided that the following conditions are met:
%
% 1. Redistributions of source code must retain the above copyright notice,
% this list of conditions and the following disclaimer.
%
% 2. Redistributions in binary form must reproduce the above copyright notice,
% this list of conditions and the following disclaimer in the documentation
% and/or other materials provided with the distribution.
%
% THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
% AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
% IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
% ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
% LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
% CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
% SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
% INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
% CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
% ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
% POSSIBILITY OF SUCH DAMAGE.;
%

clear functions; close all; clc

import casadi.*

check_acados_requirements()

%%%%% START OF MODIFICATIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% solver settings
N  = 7;
T  = 0.7; % time horizon length
x0 = [0; 0.8];

%% model dynamics
model = mass_spring_damper_system();
nx = length(model.x); % state size
nu = length(model.u); % input size

nlp_solver_type = 'SQP'; % SQP, SQP_RTI
qp_solver = 'PARTIAL_CONDENSING_HPIPM';
    % FULL_CONDENSING_HPIPM, PARTIAL_CONDENSING_HPIPM, FULL_CONDENSING_QPOASES
qp_solver_cond_N = 5; % for partial condensing
integrator_type = 'ERK'; % ERK, IRK, IRK_GNSF

%% cost
W_x = diag([1, 1]); % Weightmatrix Q
W_u = 1e-1; % Weightscalar R
% nonlinear least sqares cost
W   = blkdiag(W_x, W_u); % construct complete weitghtmatrix W
cost_y_expr = vertcat(model.x, model.u); % penalized variables in the nonlinear least square cost module (Lagrange objective term)

%% constraints
con_h_expr = vertcat(model.x(1), model.u); % define constraints path 
lh = [ -2;  -1]; % lower bound on constrained variables
uh = [ 2;  1]; % upper bound on constrained variables

%%%%% END OF MODIFICATIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% OCP formulation object
ocp = AcadosOcp();
ocp.model = model;

%% cost in nonlinear least squares form
% initial cost
ny_0 = nu;
ocp.cost.cost_type_0 = 'NONLINEAR_LS';
ocp.cost.W_0 = W_u;
ocp.cost.yref_0 = zeros(nu,1);
ocp.model.cost_y_expr_0 = model.u;

% path cost term
ny = nx + nu;
ocp.cost.cost_type = 'NONLINEAR_LS';
ocp.cost.W = W;
ocp.cost.yref = zeros(ny, 1);
ocp.model.cost_y_expr = cost_y_expr;

% terminal cost term
ny_e = nx;
ocp.cost.cost_type_e = 'NONLINEAR_LS';
ocp.cost.W_e = W_x;
ocp.cost.yref_e = zeros(ny_e, 1);
ocp.model.cost_y_expr_e = model.x;

%% define constraints
ocp.model.con_h_expr = con_h_expr;
ocp.constraints.lh = lh;
ocp.constraints.uh = uh;
ocp.constraints.x0 = x0;

%% define solver options
ocp.solver_options.N_horizon = N;
ocp.solver_options.tf = T;
ocp.solver_options.nlp_solver_type = nlp_solver_type;
ocp.solver_options.integrator_type = integrator_type;
ocp.solver_options.qp_solver = qp_solver;
ocp.solver_options.qp_solver_cond_N = qp_solver_cond_N;
ocp.solver_options.qp_solver_mu0 = 1e3;

ocp.solver_options.hessian_approx = 'GAUSS_NEWTON';
ocp.solver_options.ext_fun_compile_flags = '-O2';
ocp.solver_options.globalization = 'MERIT_BACKTRACKING';
% ... see ocp.solver_options to see what other fields can be set


%% create solver
ocp_solver = AcadosOcpSolver(ocp);


%%% Test OCP solver %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% solver initial guess
x_traj_init = zeros(nx, N+1); % states
u_traj_init = zeros(nu, N); % inputs

%% call ocp solver
% update initial state
ocp_solver.set('constr_x0', x0);

%% set trajectory initialization
ocp_solver.set('init_x', x_traj_init); % states
ocp_solver.set('init_u', u_traj_init); % inputs
ocp_solver.set('init_pi', zeros(nx, N)); % multipliers for dynamics equality constraints

%% solve and get solution
ocp_solver.solve();
utraj = ocp_solver.get('u');
xtraj = ocp_solver.get('x');

status = ocp_solver.get('status') % 0 - success
ocp_solver.print('stat')

%% plot results
ts = linspace(0, T, N+1);
figure; hold on;
States = {'p', 'v'};
for i=1:length(States)
    subplot(length(States), 1, i);
    plot(ts, xtraj(i,:)); grid on;
    ylabel(States{i});
    xlabel('t [s]')
end

figure
stairs(ts, [utraj'; utraj(end)])
ylabel('F [N]')
xlabel('t [s]')
grid on



