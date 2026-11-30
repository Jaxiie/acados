%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% TSM_PredContr, Lecture 14, AS25                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MPC problem formulation for a mass-spring-damper system
function model = mass_spring_damper_system(varargin)
import casadi.*

%%%%% START OF MODIFICATIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% system dimensions
nx = 2; % state dimensions of mass-spring-damper system
nu = 1; % output dimension


%% Parameters of the mass-spring-damper system
k = 1;  % spring constant [N/m]
c = 1;  % damping constant [Ns/m]
m = 10;  % damped mass [kg]

%% named symbolic variables
p = SX.sym('p'); % horizontal position of mass [m]
v = SX.sym('v'); % horizontal velocity of mass [m/s]
F = SX.sym('F'); % horizontal force acting on mass [N]

%% (unnamed) symbolic variables
x    = vertcat(p, v); % states position p and velocity v of the system
xdot = SX.sym('xdot', nx, 1); % state derivative (dimension)
u    = F; % output of system is the controlled force F

%% continuous-time dynamics
f_expl_expr = vertcat(v, ...
    - k/m*p - c/m*v + F/m); % explicit continuous-time dynamics
f_impl_expr = f_expl_expr - xdot; % implicit continuous-time dynamics

%% discrete dynamics
if nargin > 0
    delta_t = varargin{1};
    disc_dyn_expr = x + delta_t * f_expl_expr; % explicit Euler
else
    disc_dyn_expr = [];
end

%%%%% END OF MODIFICATIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% populate structure
model = AcadosModel();
model.x = x;
model.xdot = xdot;
model.u = u;
model.p = [];

model.f_expl_expr = f_expl_expr;
model.f_impl_expr = f_impl_expr;
model.disc_dyn_expr = disc_dyn_expr;
model.name = 'msd';
end
