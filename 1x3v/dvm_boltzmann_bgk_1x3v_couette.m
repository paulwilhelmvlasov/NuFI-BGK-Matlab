% Copyright (C) 2026 Rostislav-Paul Wilhelm
% SPDX-License-Identifier: GPL-3.0-or-later
%
% Part of NuFI-BGK. See LICENSE for licensing details.
% Please cite the corresponding publication or software repository.

% dvm_boltzmann_bgk_1x3v_couette.m
% Force-free 1x3v discrete velocity method (DVM) for diffuse-wall Couette flow.
% Strang splitting: BGK collision, finite-volume transport, BGK collision.
% Full tensor-product midpoint quadrature in (vx,vy,vz), as in full NuFI.
% Monotonic upstream-centred scheme for conservation laws (MUSCL) with
% minmod slopes and second-order strong stability-preserving Runge-Kutta
% (SSP-RK2) transport. Continuous, not moment-matched discrete Maxwellians.
% Spatial values are cell averages on a cell-centred grid.

% ========================================================================
% physical parameters
% ========================================================================

L = 1.0;
rho0 = 1.0;
u0 = [0 0 0];
T0 = 0.5;

Tw = [0.5 0.5];                   % left and right wall temperatures
uw = [0 -1 0; 0 1 0];          % wall velocities (ux,uy,uz)

mode = 'vhs';                 % Variable hard sphere (VHS) or constant frequency
mu_ref = 0.3/sqrt(2);
omega = 0.5;
nu_constant = 1.0;

% ========================================================================
% numerical parameters
% ========================================================================

Nx = 101;                     % number of spatial cells (not wall nodes)
Nv = 16;                      % quadrature nodes per velocity direction
vmax = 6.0;
dt = 0.05;                    % requested upper bound on the time step
Tend = 8.0;
courant_number = 0.5;         % upper bound on dt*max(abs(vx))/dx
fv_order = 1;                 % 1: upwind; 2: MUSCL
make_plot = true;
plot_stride = 10;
verbose = true;
save_solution = false;
output_dir = pwd;

% Optional settings, following the 1x3v NuFI and 1x1v DVM interfaces.
% NuFI-specific settings (interp_method, tol, max_iter, batch_size) are unused.
if exist('bgk_settings','var')
    if isfield(bgk_settings,'L'), L = bgk_settings.L; end
    if isfield(bgk_settings,'rho0'), rho0 = bgk_settings.rho0; end
    if isfield(bgk_settings,'u0'), u0 = bgk_settings.u0; end
    if isfield(bgk_settings,'T0'), T0 = bgk_settings.T0; end
    if isfield(bgk_settings,'Tw'), Tw = bgk_settings.Tw; end
    if isfield(bgk_settings,'uw'), uw = bgk_settings.uw; end
    if isfield(bgk_settings,'mode'), mode = bgk_settings.mode; end
    if isfield(bgk_settings,'mu_ref'), mu_ref = bgk_settings.mu_ref; end
    if isfield(bgk_settings,'omega'), omega = bgk_settings.omega; end
    if isfield(bgk_settings,'nu_constant'), nu_constant = bgk_settings.nu_constant; end
    if isfield(bgk_settings,'Nx'), Nx = bgk_settings.Nx; end
    if isfield(bgk_settings,'Nv'), Nv = bgk_settings.Nv; end
    if isfield(bgk_settings,'vmax'), vmax = bgk_settings.vmax; end
    if isfield(bgk_settings,'dt'), dt = bgk_settings.dt; end
    if isfield(bgk_settings,'Tend'), Tend = bgk_settings.Tend; end
    if isfield(bgk_settings,'CFL'), courant_number = bgk_settings.CFL; end
    if isfield(bgk_settings,'courant_number'), courant_number = bgk_settings.courant_number; end
    if isfield(bgk_settings,'fv_order'), fv_order = bgk_settings.fv_order; end
    if isfield(bgk_settings,'make_plot'), make_plot = bgk_settings.make_plot; end
    if isfield(bgk_settings,'plot_stride'), plot_stride = bgk_settings.plot_stride; end
    if isfield(bgk_settings,'verbose'), verbose = bgk_settings.verbose; end
    if isfield(bgk_settings,'save_solution'), save_solution = bgk_settings.save_solution; end
    if isfield(bgk_settings,'output_dir'), output_dir = bgk_settings.output_dir; end
    if isfield(bgk_settings,'collision_model'), mode = bgk_settings.collision_model; end
    if isfield(bgk_settings,'plot_results'), make_plot = bgk_settings.plot_results; end
    if isfield(bgk_settings,'nt_plot'), plot_stride = bgk_settings.nt_plot; end
end

% ========================================================================
% grids and time step
% ========================================================================

dx = L/Nx;
x = ((1:Nx).'-0.5)*dx;
dv = 2*vmax/Nv;
v = -vmax+((1:Nv)-0.5)*dv;
[VX,VY,VZ] = ndgrid(v,v,v);
vel = [VX(:),VY(:),VZ(:)]; Nvel = size(vel,1);
vx = vel(:,1); vy = vel(:,2);
% Moment and shear-stress quadrature weights.
psi = dv^3*[ones(Nvel,1),vel,0.5*sum(vel.^2,2)];
psi_xy = dv^3*vx.*vy;
positive = vx>0; negative = vx<0;
flux_weight = dv^3*vx;
% Positive and negative transport velocities for upwind fluxes.
vp = max(vx.',0); vm = min(vx.',0);
dt_target = dt;
dt_max = min(dt_target,courant_number*dx/max(abs(vx)));
nsteps = ceil(Tend/dt_max); dt = Tend/nsteps;
times = (0:nsteps)*dt;
actual_courant_number = dt*max(abs(vx))/dx;
P0 = [rho0,u0,T0];
wallP = [1,uw(1,:),Tw(1);1,uw(2,:),Tw(2)];
wallF = maxwellian(wallP,vel);
% Half-space mass fluxes of unit-density wall Maxwellians.
left_den = wallF(1,positive)*flux_weight(positive);
right_den = -wallF(2,negative)*flux_weight(negative);

% ========================================================================
% initial condition and histories
% ========================================================================

% F(i,j) approximates the distribution in spatial cell i at velocity j.
% The initial cell averages are uniform; the wall law is imposed on faces.
F = repmat(maxwellian(P0,vel),Nx,1);
[P,shear] = moments(F,psi,psi_xy);
[~,sigma,wall_flux] = wall_state(F,wallF,positive,negative,flux_weight,left_den,right_den);
P_hist = zeros(Nx,5,nsteps+1); P_hist(:,:,1) = P;
sigma_hist = zeros(2,nsteps+1); sigma_hist(:,1) = sigma;
mass_hist = zeros(1,nsteps+1); mass_hist(1) = dx*sum(P(:,1));
shear_hist = zeros(Nx,nsteps+1); shear_hist(:,1) = shear;
flux_hist = zeros(2,nsteps+1); flux_hist(:,1) = wall_flux;
change_hist = zeros(1,nsteps);
% Compatibility with NuFI output: there is no nonlinear iteration in DVM.
iterations = zeros(1,nsteps); residual_hist = nan(1,nsteps);
if verbose
    fprintf('DVM 1x3v Couette: Nx=%d, Nv=%d^3, dt=%g, Courant number=%g, steps=%d\n',Nx,Nv,dt,actual_courant_number,nsteps);
end
if make_plot, fig=figure; draw_profiles(fig,x,P,shear,0); end

% ========================================================================
% time stepping
% ========================================================================

for n = 1:nsteps
    Pold = P;
    % Strang splitting: collision half-step, transport, collision half-step.
    F = collision_step(F,vel,psi,mode,mu_ref,omega,nu_constant,0.5*dt);
    F = transport_step_ssprk2(F,vp,vm,dx,dt,fv_order,wallF,positive,negative,flux_weight,left_den,right_den);
    F = collision_step(F,vel,psi,mode,mu_ref,omega,nu_constant,0.5*dt);
    [P,shear] = moments(F,psi,psi_xy);
    [~,sigma,wall_flux] = wall_state(F,wallF,positive,negative,flux_weight,left_den,right_den);
    P_hist(:,:,n+1) = P; sigma_hist(:,n+1) = sigma;
    mass_hist(n+1) = dx*sum(P(:,1));
    shear_hist(:,n+1) = shear; flux_hist(:,n+1) = wall_flux;
    change_hist(n) = max(abs(P(:)-Pold(:)))/dt;
    if mod(n,plot_stride)==0 || n==nsteps
        if verbose
            fprintf('t=%7.3f  change/dt=%9.2e  mass=%9.6f  wall flux=%9.2e\n',times(n+1),change_hist(n),mass_hist(n+1),max(abs(wall_flux)));
        end
        if make_plot, draw_profiles(fig,x,P,shear,times(n+1)); end
    end
end

% Same macroscopic workspace outputs and MAT-file fields as NuFI.
rho = P(:,1); u = P(:,2:4); T = P(:,5);
wall_flux_hist = flux_hist;
method_file = 'dvm_boltzmann_bgk_1x3v_couette';
test_case = 'couette'; collision_model = mode;
rho_hist = reshape(P_hist(:,1,:),Nx,nsteps+1);
u_hist = P_hist(:,2:4,:);
T_hist = reshape(P_hist(:,5,:),Nx,nsteps+1);
p_hist = rho_hist.*T_hist;
nonlinear_residual = residual_hist;
if save_solution
    if ~exist(output_dir,'dir'), mkdir(output_dir); end
    output_file = fullfile(output_dir,[method_file '.mat']);
    % F is the final distribution only; previous distributions are not saved.
    save(output_file,'method_file','test_case','x','v','times','dt','Tend','Nx','Nv','vmax', ...
         'L','rho0','u0','T0','Tw','uw','P0','wallP','mode','collision_model','mu_ref','omega','nu_constant', ...
         'P_hist','sigma_hist','rho_hist','u_hist','T_hist','p_hist','rho','u','T','mass_hist','shear_hist', ...
         'flux_hist','change_hist','iterations','residual_hist','nonlinear_residual', ...
         'dt_target','courant_number','actual_courant_number','fv_order','dx','dv','vel','F');
    if verbose, fprintf('Saved data to %s\n',output_file); end
end

% ========================================================================
% local functions
% ========================================================================

function F = collision_step(F,vel,psi,mode,mu_ref,omega,nu_constant,dt)
% Exponential BGK update with frequency and Maxwellian frozen during the
% collision substep, as in the 1x1v DVM. Exact for moment-matched Maxwellians;
% the sampled continuous Maxwellian introduces a velocity quadrature defect.
if strcmp(mode,'constant') && nu_constant==0, return; end
[P,~] = moments(F,psi,[]);
if strcmp(mode,'vhs')
    nu = P(:,1).*P(:,5).^(1-omega)/mu_ref;
else
    nu = nu_constant+zeros(size(P,1),1);
end
M = maxwellian(P,vel);
F = M+exp(-dt*nu).*(F-M);
end

function F = transport_step_ssprk2(F,vp,vm,dx,dt,fv_order,wallF,pos,neg,fw,left_den,right_den)
% Recompute diffuse wall densities in each Runge-Kutta stage.
F1 = F+dt*transport_rhs(F,vp,vm,dx,fv_order,wallF,pos,neg,fw,left_den,right_den);
F = 0.5*F+0.5*(F1+dt*transport_rhs(F1,vp,vm,dx,fv_order,wallF,pos,neg,fw,left_den,right_den));
end

function rhs = transport_rhs(F,vp,vm,dx,fv_order,wallF,pos,neg,fw,left_den,right_den)
% A ghost row contains diffuse incoming values and copied outgoing values.
% Copying outgoing values makes their minmod slope at the wall zero, so
% the outgoing face trace equals the adjacent cell value. The wall density
% is therefore consistent with the very same outgoing numerical flux.
ghost = wall_state(F,wallF,pos,neg,fw,left_den,right_den);
if fv_order==1
    slope = zeros(size(F));
elseif fv_order==2
    ext = [ghost(1,:);F;ghost(2,:)];
    slope = minmod(ext(2:end-1,:)-ext(1:end-2,:),ext(3:end,:)-ext(2:end-1,:));
else
    error('fv_order must be 1 or 2.');
end
% At interior faces, use the left and right reconstructed traces. At the
% walls, the incoming traces are prescribed by the diffuse wall law.
flux = [ghost(1,:);F+0.5*slope].*vp+[F-0.5*slope;ghost(2,:)].*vm;
rhs = -diff(flux,1,1)/dx;
end

function value = minmod(a,b)
value = 0.5*(sign(a)+sign(b)).*min(abs(a),abs(b));
end

function [ghost,sigma,wall_flux] = wall_state(F,wallF,pos,neg,fw,left_den,right_den)
% sigma is chosen so that the total normal mass flux through each wall is 0.
sigma = [-F(1,neg)*fw(neg)/left_den; F(end,pos)*fw(pos)/right_den];
ghost = F([1,end],:);
ghost(1,pos) = sigma(1)*wallF(1,pos);
ghost(2,neg) = sigma(2)*wallF(2,neg);
% Ghost rows contain exactly the velocity traces used in the wall flux.
wall_flux = ghost*fw;
end

function M = maxwellian(P,vel)
% P=(rho,ux,uy,uz,T); rows of M are spatial points, columns velocities.
speed2 = (vel(:,1).'-P(:,2)).^2+(vel(:,2).'-P(:,3)).^2+(vel(:,3).'-P(:,4)).^2;
M = P(:,1)./(2*pi*P(:,5)).^(3/2).*exp(-0.5*speed2./P(:,5));
end

function [P,shear] = moments(F,psi,psi_xy)
% U=(rho,jx,jy,jz,E), with E the total kinetic energy density.
U = F*psi; rho = U(:,1); u = U(:,2:4)./rho;
T = (2*U(:,5)./rho-sum(u.^2,2))/3;
P = [rho,u,T];
if isempty(psi_xy), shear = []; else, shear = F*psi_xy-rho.*u(:,1).*u(:,2); end
end

function draw_profiles(fig,x,P,shear,t)
figure(fig); clf;
subplot(2,2,1); plot(x,P(:,1),'LineWidth',1.5); ylabel('\rho'); grid on;
subplot(2,2,2); plot(x,P(:,3),'LineWidth',1.5); ylabel('u_y'); grid on;
subplot(2,2,3); plot(x,P(:,5),'LineWidth',1.5); ylabel('T'); xlabel('x'); grid on;
subplot(2,2,4); plot(x,shear,'LineWidth',1.5); ylabel('P_{xy}'); xlabel('x'); grid on;
sgtitle(sprintf('DVM 1x3v Couette flow, t = %.3f',t)); drawnow;
end
