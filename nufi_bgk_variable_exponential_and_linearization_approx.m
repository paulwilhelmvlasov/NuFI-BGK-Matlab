% Copyright (C) 2026 Rostislav-Paul Wilhelm
% SPDX-License-Identifier: GPL-3.0-or-later
%
% Part of NuFI-BGK. See LICENSE for licensing details.
% Please cite the corresponding publication or software repository.

% nufi_bgk_variable_exponential_and_linearization_approx.m
% Force-free Numerical Flow Iteration (NuFI) with Bhatnagar-Gross-Krook
% (BGK) collisions in one spatial and one velocity dimension (1x1v).
% Section 8 of the consolidated derivation: freeze the collision frequency
% at the right endpoint of each characteristic interval, interpolate the
% Maxwellian linearly, and integrate the exponential factor analytically.
% First order in time for variable frequency; second order for constant frequency.
% Only rho, u and T are stored over time, not phase-space snapshots.
% Velocity integration uses composite trapezoidal quadrature. The continuous
% Maxwellian moment identity is only approximate on a finite velocity grid.

% This approximates the Maxwellian with a linear interpolation in time 
% while also assuming that the variable frequency is set to the right end
% point value of along the characteristic, i.e., assumed constant along a
% characteristic for 1 time step.

% Notation used throughout the script:
% x, v: spatial and velocity grids; X, V: corresponding phase-space arrays.
% Nx, Nv: number of spatial and velocity grid points.
% dt, Tend, nsteps: time-step size, final time, number of time steps.
% rho, u, T, j, p: density, bulk velocity, temperature, momentum, pressure.
% nu: collision frequency; M: Maxwellian; f: distribution function.
% U: conservative moments [rho, j, kinetic energy density].
% state: primitive moments [rho, u, T]; history stores these over time.
% xL, xR, Lx, dx: left/right boundaries, domain length, spatial grid spacing.
% bc_type: boundary condition type; mu_ref: reference viscosity;
% omega: exponent in the variable hard sphere (VHS) viscosity law.
% Subscripts old/new: endpoints of a characteristic interval;
% adv: departure point x-dt*v; init/eq: initial/equilibrium quantities.

% Select a test case and edit the parameters below.
% test_case = 'homogeneous_relaxation';
test_case = 'shock_tube';

% Spatial interpolation of rho, u and T using MATLAB interp1.
interp_method = 'linear';  % 'linear' or 'spline' (cubic spline)

plot_results = true;
nt_plot = 1;    % Update plots every nt_plot time steps
Nx_plot = 200;  % Independent spatial resolution for phase-space plotting
Nv_plot = 96;   % Independent velocity resolution for phase-space plotting
save_solution = false;
Nv_snapshot = 401;  % Independent velocity resolution for saved relaxation distributions
output_dir = pwd;   % Directory for saved data

% Optional settings supplied by either comparison driver.
if exist('bgk_settings','var')
    if isfield(bgk_settings,'test_case'), test_case = bgk_settings.test_case; end
    if isfield(bgk_settings,'interp_method'), interp_method = bgk_settings.interp_method; end
    if isfield(bgk_settings,'plot_results'), plot_results = bgk_settings.plot_results; end
    if isfield(bgk_settings,'nt_plot'), nt_plot = bgk_settings.nt_plot; end
    if isfield(bgk_settings,'Nx_plot'), Nx_plot = bgk_settings.Nx_plot; end
    if isfield(bgk_settings,'Nv_plot'), Nv_plot = bgk_settings.Nv_plot; end
    if isfield(bgk_settings,'save_solution'), save_solution = bgk_settings.save_solution; end
    if isfield(bgk_settings,'Nv_snapshot'), Nv_snapshot = bgk_settings.Nv_snapshot; end
    if isfield(bgk_settings,'output_dir'), output_dir = bgk_settings.output_dir; end
end

method_name = 'Right-endpoint exponential NuFI-BGK';
method_file = 'nufi_bgk_variable_exponential_and_linearization_approx';
max_bisection = 48;      % Number of bisection iterations per spatial point
max_bound_doublings = 30; % Maximum number of upper-bound doublings

switch test_case
    case 'homogeneous_relaxation'
        collision_model = 'constant';  % 'constant' or 'vhs'
        nu_constant = 1;
        mu_ref = 1;
        omega = 0.5;                   % variable hard sphere exponent
        dt = 0.05;
        Tend = 5;
        xL = 0;
        xR = 4*pi;
        Nx = 32;
        Nv = 256;
        vmax = 12;
        bc_type = 'periodic';
        u_beam = 1.5;
        T_beam = 0.5;
        rho_eq = 1;
        u_eq = 0;
        T_eq = T_beam+u_beam^2;
        f0 = @(X,V) 0.5*maxwellian(V,1,u_beam,T_beam) ...
                    +0.5*maxwellian(V,1,-u_beam,T_beam);
        left_state = [rho_eq,u_eq,T_eq];  % unused for periodic boundaries
        right_state = left_state;

    case 'shock_tube'
        % Same Sod states and viscosity law as nufi_bgk_variable.m.
        % The velocity dimension is one, not three as in the reference paper.
        collision_model = 'vhs';
        nu_constant = 1;
        mu_ref = 0.02;
        omega = 0.5;
        dt = 0.08;
        Tend = 0.08;
        xL = 0;
        xR = 1;
        Nx = 400;
        Nv = 22;
        vmax = 5;
        bc_type = 'constant_extension';
        rho_L = 1;
        u_L = 0;
        T_L = 1;
        rho_R = 1/8;
        u_R = 0;
        T_R = 4/5;
        x_mid = (xL+xR)/2;
        left_state = [rho_L,u_L,T_L];
        right_state = [rho_R,u_R,T_R];
        f0 = @(X,V) (X<x_mid).*maxwellian(V,rho_L,u_L,T_L) ...
                   +(X>=x_mid).*maxwellian(V,rho_R,u_R,T_R);

    otherwise
        error('Unknown test case: %s.',test_case)
end

% Optional numerical and collision parameters override the selected test defaults.
if exist('bgk_settings','var')
    if isfield(bgk_settings,'Nx'), Nx = bgk_settings.Nx; end
    if isfield(bgk_settings,'Nv'), Nv = bgk_settings.Nv; end
    if isfield(bgk_settings,'dt'), dt = bgk_settings.dt; end
    if isfield(bgk_settings,'Tend'), Tend = bgk_settings.Tend; end
    if isfield(bgk_settings,'vmax'), vmax = bgk_settings.vmax; end
    if isfield(bgk_settings,'nu_constant'), nu_constant = bgk_settings.nu_constant; end
    if isfield(bgk_settings,'mu_ref'), mu_ref = bgk_settings.mu_ref; end
    if isfield(bgk_settings,'omega'), omega = bgk_settings.omega; end
end

if strcmp(collision_model,'constant')
    nu = @(rho,T) nu_constant+zeros(size(rho));
elseif strcmp(collision_model,'vhs')
    nu = @(rho,T) rho.*T.^(1-omega)/mu_ref;
else
    error('Unknown collision model.')
end

% Time and phase-space grids. Retain the original right-endpoint time grid.
nsteps = round(Tend/dt);
times = (0:nsteps)*dt;
Lx = xR-xL;
dx = Lx/Nx;
if strcmp(bc_type,'periodic')
    x = xL+(0:Nx-1)'*dx;
else
    x = xL+((0:Nx-1)'+0.5)*dx;
end
v = linspace(-vmax,vmax,Nv);
[X,V] = ndgrid(x,v);
X_adv = X-dt*V;

% Composite trapezoidal velocity quadrature for (rho,j,E_kin).
% Multiplication by these three columns computes all moments in one pass.
w = (v(2)-v(1))*ones(Nv,1);
w([1,end]) = 0.5*w([1,end]);
moment_weights = [w,w.*v(:),0.5*w.*v(:).^2];

% Initial moments and macroscopic history: columns are rho, u, T.
f_init = f0(X,V);
U_initial = f_init*moment_weights;
state_initial = primitive_moments(U_initial);
history = zeros(Nx,3,nsteps+1);
history(:,:,1) = state_initial;
iterations = zeros(nsteps,1);
nonlinear_residual = zeros(nsteps,1);
moment_defect = zeros(nsteps,1);
max_dt_nu = zeros(nsteps+1,1);
max_dt_nu(1) = dt*max(nu(state_initial(:,1),state_initial(:,3)));

% Analytic homogeneous solution (also valid for the VHS model since its
% exact collision-only evolution leaves rho and T unchanged).
if strcmp(test_case,'homogeneous_relaxation')
    nu_eq = nu(rho_eq,T_eq);
    M_eq = maxwellian(V,rho_eq,u_eq,T_eq);
    f_exact = @(t) M_eq+exp(-nu_eq*t)*(f_init-M_eq);
    relative_error = zeros(nsteps+1,1);
    relaxation = zeros(nsteps+1,1);
    relaxation(1) = 1;
    neq_initial = norm(f_init-M_eq,'fro');
    invariant_error = zeros(nsteps+1,3);
    initial_invariants = mean(U_initial,1);
end

fprintf('%s: %s, Nx=%d, Nv=%d, dt=%.6g, Tend=%.6g\n', ...
    method_name,test_case,Nx,Nv,dt,Tend)
fprintf('Transport CFL (Courant-Friedrichs-Lewy number) = %.6g, initial max(dt*nu) = %.6g\n', ...
    dt*vmax/dx,max_dt_nu(1))

% Initialise the plots once, then update the same figure during time stepping.
if plot_results
    % Independent plotting grid; the solver and its quadrature use X,V.
    if strcmp(bc_type,'periodic')
        x_plot = xL+(0:Nx_plot-1)'*(Lx/Nx_plot);
    else
        x_plot = linspace(xL,xR,Nx_plot)';
    end
    v_plot = linspace(-vmax,vmax,Nv_plot);
    if strcmp(test_case,'homogeneous_relaxation')
        % A single spatial slice suffices for the homogeneous distribution.
        X_plot = x_plot(1)+zeros(size(v_plot));
        V_plot = v_plot;
    else
        [X_plot,V_plot] = ndgrid(x_plot,v_plot);
    end
    f_init_plot = f0(X_plot,V_plot);
    fig = figure('Name',[method_name ' - ' test_case]);
    if strcmp(test_case,'homogeneous_relaxation')
        M_eq_plot = maxwellian(V_plot,rho_eq,u_eq,T_eq);
        f_exact_plot = @(t) M_eq_plot+exp(-nu_eq*t)*(f_init_plot-M_eq_plot);
        subplot(2,2,1)
        h = plot(v_plot,f_init_plot,':',v_plot,f_init_plot,'-', ...
                 v_plot,f_exact_plot(0),'--',v_plot,M_eq_plot,'-.','LineWidth',1.3);
        h_f = h(2); h_f_exact = h(3);
        xlabel('v'); ylabel('f'); h_title = title('Distribution at t=0'); grid on
        legend('Initial','NuFI','Exact','Equilibrium','Location','best')
        subplot(2,2,2)
        h_error = semilogy(times(1),max(relative_error(1),eps),'LineWidth',1.3);
        xlabel('t'); ylabel('Relative error'); title('Distribution error'); grid on
        subplot(2,2,3)
        h = semilogy(times(1),max(relaxation(1),eps),'-', ...
                     times,exp(-nu_eq*times),'--','LineWidth',1.3);
        h_relax = h(1);
        xlabel('t'); ylabel('||f-M|| / ||f_0-M||'); title('Homogeneous relaxation'); grid on
        legend('NuFI','Exact','Location','best')
        subplot(2,2,4)
        h_invariants = semilogy([times(1);times(1)], ...
                                 repmat(max(invariant_error(1,:),eps),2,1),'LineWidth',1.3);
        xlabel('t'); ylabel('Error'); title('Global moment errors'); grid on
        legend('Mass (rel.)','Momentum (abs.)','Energy (rel.)','Location','best')
    else
        subplot(2,3,1)
        h_f = imagesc(x_plot,v_plot,f_init_plot.'); axis xy; colorbar
        xlabel('x'); ylabel('v'); h_title = title('f at t=0');
        subplot(2,3,2)
        h = plot(x,state_initial(:,1),'--',x,state_initial(:,1),'-','LineWidth',1.3);
        h_rho = h(2);
        xlabel('x'); ylabel('\rho'); title('Density'); grid on
        subplot(2,3,3)
        h = plot(x,state_initial(:,2),'--',x,state_initial(:,2),'-','LineWidth',1.3);
        h_u = h(2);
        xlabel('x'); ylabel('u'); title('Bulk velocity'); grid on
        subplot(2,3,4)
        h = plot(x,state_initial(:,3),'--',x,state_initial(:,3),'-','LineWidth',1.3);
        h_T = h(2);
        xlabel('x'); ylabel('T'); title('Temperature'); grid on
        subplot(2,3,5)
        p_initial = state_initial(:,1).*state_initial(:,3);
        h = plot(x,p_initial,'--',x,p_initial,'-','LineWidth',1.3);
        h_p = h(2);
        xlabel('x'); ylabel('p'); title('Pressure'); grid on
        subplot(2,3,6)
        nu_initial = nu(state_initial(:,1),state_initial(:,3));
        h = plot(x,nu_initial,'--',x,nu_initial,'-','LineWidth',1.3);
        h_nu = h(2);
        xlabel('x'); ylabel('\nu'); title('Collision frequency'); grid on
        legend('Initial','Current','Location','best')
    end
    drawnow
end

% Time stepping.
solver_timer = tic;
for n = 1:nsteps
    % Reconstruct f(t_{n-1},x-dt*v,v) using only the moment history.
    F_adv = reconstruct(X_adv,V,n-1,dt,x,xL,xR,bc_type, ...
                        left_state,right_state,history,f0,nu,interp_method);
    [rho_old,u_old,T_old] = moments_at(X_adv,history(:,:,n), ...
                        x,xL,xR,bc_type,left_state,right_state,interp_method);
    M_old = maxwellian(V,rho_old,u_old,T_old);

    % Known conservative moment vectors from Section 8 of the notes:
    % R = moments of f(t_{n-1},x-dt*v,v),
    % S = moments of M(t_{n-1},x-dt*v,v).
    R = F_adv*moment_weights;
    S = M_old*moment_weights;

    % Solve for dt_nu = dt*nu(t_n,x), then recover the conservative moments.
    % No additional velocity integration is needed during bisection.
    if strcmp(collision_model,'constant')
        dt_nu = dt*nu_constant+zeros(Nx,1);
        iterations(n) = 0;
    else
        % The residual is dt_nu - dt*nu(rho,T), with rho and T computed
        % from the trial conservative moments (see endpoint_residual).
        % Initially search on [0,1] independently at each spatial point.
        lower = zeros(Nx,1);
        upper = ones(Nx,1);
        residual_upper = endpoint_residual(upper,R,S,dt,nu);
        for k = 1:max_bound_doublings
            % Double the upper bound only where the residual is negative.
            below = residual_upper<0;
            if ~any(below)
                break
            end
            upper(below) = 2*upper(below);
            residual_upper = endpoint_residual(upper,R,S,dt,nu);
        end

        % Bisect the interval. A negative residual places the unique
        % solution to the right of the midpoint, provided it is bracketed.
        for k = 1:max_bisection
            middle = 0.5*(lower+upper);
            below = endpoint_residual(middle,R,S,dt,nu)<0;
            lower(below) = middle(below);
            upper(~below) = middle(~below);
        end
        dt_nu = 0.5*(lower+upper);
        iterations(n) = max_bisection;
    end
    U = endpoint_moments(dt_nu,R,S);
    % Report the scalar equation residual even if bisection did not succeed.
    state = primitive_moments(U);
    nonlinear_residual(n) = relative_residual(dt_nu,dt*nu(state(:,1),state(:,3)));

    % Store the new macroscopic quantities, and check the moments of the
    % reconstructed distribution. F_now is diagnostic only; the next step
    % reconstructs F_adv from history, never from F_now.
    history(:,:,n+1) = primitive_moments(U);
    rho_n = history(:,1,n+1);
    u_n = history(:,2,n+1);
    T_n = history(:,3,n+1);
    nu_n = nu(rho_n,T_n);
    M_n = maxwellian(V,rho_n,u_n,T_n);
    [q,c0,c1] = bgk_time_weights(dt*nu_n);
    F_now = q.*F_adv+c0.*M_old+c1.*M_n;
    moment_defect(n) = relative_residual(F_now*moment_weights,U);
    max_dt_nu(n+1) = dt*max(nu_n);

    if strcmp(test_case,'homogeneous_relaxation')
        F_exact = f_exact(times(n+1));
        relative_error(n+1) = norm(F_now-F_exact,'fro')/norm(F_exact,'fro');
        relaxation(n+1) = norm(F_now-M_eq,'fro')/neq_initial;
        invariant_error(n+1,:) = abs(mean(F_now*moment_weights,1)-initial_invariants) ...
                               ./max(abs(initial_invariants),[eps,1,eps]);
    end
    if mod(n,max(1,ceil(nsteps/10)))==0 || n==nsteps
        fprintf('step %4d/%d, t=%.6g, max(dt*nu)=%.4g, iterations=%d, residual=%.3e\n', ...
            n,nsteps,times(n+1),max_dt_nu(n+1),iterations(n),nonlinear_residual(n))
    end

    % Update plots every nt_plot steps and always at the final step.
    if plot_results && (mod(n,nt_plot)==0 || n==nsteps)
        F_plot = reconstruct(X_plot,V_plot,n,dt,x,xL,xR,bc_type, ...
                             left_state,right_state,history,f0,nu,interp_method);
        if strcmp(test_case,'homogeneous_relaxation')
            set(h_f,'YData',F_plot)
            set(h_f_exact,'YData',f_exact_plot(times(n+1)))
            set(h_title,'String',sprintf('Distribution at t=%.3g',times(n+1)))
            set(h_error,'XData',times(1:n+1),'YData',max(relative_error(1:n+1),eps))
            set(h_relax,'XData',times(1:n+1),'YData',max(relaxation(1:n+1),eps))
            for ip = 1:3
                set(h_invariants(ip),'XData',times(1:n+1), ...
                    'YData',max(invariant_error(1:n+1,ip),eps))
            end
        else
            set(h_f,'CData',F_plot.')
            set(h_title,'String',sprintf('f at t=%.3g',times(n+1)))
            set(h_rho,'YData',rho_n)
            set(h_u,'YData',u_n)
            set(h_T,'YData',T_n)
            set(h_p,'YData',rho_n.*T_n)
            set(h_nu,'YData',nu_n)
        end
        drawnow
    end
end

solver_seconds = toc(solver_timer);  % Wall-clock seconds for the time-stepping loop.

% Convenient outputs matching the previous script's history layout.
rho_hist = reshape(history(:,1,:),Nx,nsteps+1);
u_hist = reshape(history(:,2,:),Nx,nsteps+1);
T_hist = reshape(history(:,3,:),Nx,nsteps+1);
j_hist = rho_hist.*u_hist;
p_hist = rho_hist.*T_hist;
f_final = F_now;
nu_final = nu(rho_hist(:,end),T_hist(:,end));

fprintf('Maximum nonlinear residual: %.3e\n',max(nonlinear_residual))
fprintf('Maximum moment defect (reconstruction vs. stored moments): %.3e\n',max(moment_defect))
if strcmp(test_case,'homogeneous_relaxation')
    fprintf('Final relative distribution error: %.6e\n',relative_error(end))
end

if save_solution
    output_file = fullfile(output_dir,[method_file '_' test_case '.mat']);
    save(output_file,'x','v','times','dt','Nx','Nv','vmax','Tend', ...
         'method_name','test_case','interp_method','collision_model', ...
         'nu_constant','mu_ref','omega','xL','xR', ...
         'rho_hist','u_hist','j_hist','T_hist','p_hist','f_final', ...
         'nu_final','iterations','nonlinear_residual','moment_defect','max_dt_nu', ...
         'solver_seconds','bc_type','left_state','right_state')
    if strcmp(test_case,'homogeneous_relaxation')
        % Reconstruct a velocity slice at x(1) from the completed moment history.
        % Each row of f_snapshots is the distribution at the corresponding time.
        % This is a separate plotting grid, not the solver's velocity quadrature.
        v_snapshots = linspace(-vmax,vmax,Nv_snapshot);
        X_snapshot = x(1)+zeros(size(v_snapshots));
        f_initial_snapshot = f0(X_snapshot,v_snapshots);
        M_eq_snapshot = maxwellian(v_snapshots,rho_eq,u_eq,T_eq);
        f_snapshots = zeros(nsteps+1,Nv_snapshot);
        f_exact_snapshots = zeros(nsteps+1,Nv_snapshot);
        for snapshot_step = 0:nsteps
            f_snapshots(snapshot_step+1,:) = reconstruct( ...
                X_snapshot,v_snapshots,snapshot_step,dt,x,xL,xR,bc_type, ...
                left_state,right_state,history,f0,nu,interp_method);
            f_exact_snapshots(snapshot_step+1,:) = M_eq_snapshot ...
                +exp(-nu_eq*times(snapshot_step+1))*(f_initial_snapshot-M_eq_snapshot);
        end
        % These three diagnostic histories use the original solver quadrature.
        % invariant_error columns: relative mass, absolute spatially averaged
        % momentum, relative kinetic energy (as in the live diagnostic plots).
        save(output_file,'relative_error','relaxation','invariant_error', ...
             'nu_eq','rho_eq','u_eq','T_eq','u_beam','T_beam', ...
             'v_snapshots','f_snapshots','f_exact_snapshots','M_eq_snapshot','-append')
    end
    fprintf('Saved data to %s\n',output_file)
end

% ------------------------------------------------------------------------
% Local functions (the main program above is a script).
% ------------------------------------------------------------------------

function state = primitive_moments(U)
    rho = U(:,1);
    u = U(:,2)./rho;
    T = 2*U(:,3)./rho-u.^2;
    state = [rho,u,T];
end

function value = relative_residual(U,V)
    difference = abs(U-V)./max(1,max(abs(U),abs(V)));
    value = max(difference(:));
end

function M = maxwellian(v,rho,u,T)
    M = rho./sqrt(2*pi*T).*exp(-0.5*(v-u).^2./T);
end

function [rho,u,T] = moments_at(Xq,state,x,xL,xR,bc_type,left_state,right_state,interp_method)
    % Xq: positions along the characteristics at the requested time.
    % state: values of [rho,u,T] at the spatial grid points x.
    % Use the same interpolation method for all three quantities.
    if strcmp(bc_type,'periodic')
        % Wrap the positions and repeat the first sample at the right boundary.
        % With 'spline', interp1 uses a cubic spline on this extended interval;
        % its endpoint derivatives are not constrained to be periodic.
        Xq = xL+mod(Xq-xL,xR-xL);
        values = interp1([x;xR],[state;state(1,:)],Xq(:),interp_method);
    else
        % Prescribe [rho,u,T] at the two physical boundaries and extend
        % these values constantly outside the domain. Interpolate inside.
        Xq = min(max(Xq,xL),xR);
        values = interp1([xL;x;xR],[left_state;state;right_state],Xq(:),interp_method);
    end
    rho = reshape(values(:,1),size(Xq));
    u = reshape(values(:,2),size(Xq));
    T = reshape(values(:,3),size(Xq));
end

function f = reconstruct(X,V,n,dt,x,xL,xR,bc_type,left_state,right_state,history,f0,nu,interp_method)
    % Trace the characteristic backward from (t_n,X,V). Accumulate the
    % Maxwellian contributions, each multiplied by the exponential factor
    % for all the later intervals. Evaluate f0 at the final footpoint.
    if n==0
        X0 = X;
        if strcmp(bc_type,'periodic')
            X0 = xL+mod(X0-xL,xR-xL);
        end
        f = f0(X0,V);
        return
    end
    f = zeros(size(X));
    exp_factor = ones(size(X));
    Xk = X;
    [rho_k,u_k,T_k] = moments_at(Xk,history(:,:,n+1), ...
                                  x,xL,xR,bc_type,left_state,right_state,interp_method);
    M_k = maxwellian(V,rho_k,u_k,T_k);
    for k = n:-1:1
        Xprev = Xk-dt*V;
        [rho_prev,u_prev,T_prev] = moments_at(Xprev,history(:,:,k), ...
                                  x,xL,xR,bc_type,left_state,right_state,interp_method);
        M_prev = maxwellian(V,rho_prev,u_prev,T_prev);

        % dt_nu = dt*nu(t_k,Xk), evaluated at the right endpoint.
        % At the beginning of iteration k:
        % exp_factor = exp(-dt*sum_{j=k+1}^n nu(t_j,Xj)).
        dt_nu = dt*nu(rho_k,T_k);
        [q,c0,c1] = bgk_time_weights(dt_nu);
        f = f+exp_factor.*(c0.*M_prev+c1.*M_k);
        exp_factor = exp_factor.*q;

        Xk = Xprev;
        rho_k = rho_prev;
        T_k = T_prev;
        M_k = M_prev;
    end
    if strcmp(bc_type,'periodic')
        Xk = xL+mod(Xk-xL,xR-xL);
    end
    f = f+exp_factor.*f0(Xk,V);
end

function U = endpoint_moments(dt_nu,R,S)
    % U = weight_R*R + (1-weight_R)*S,
    % weight_R = dt_nu/(exp(dt_nu)-1), with limit 1 at dt_nu=0.
    % Use its Taylor expansion near zero to avoid cancellation.
    weight_R = zeros(size(dt_nu));
    small = abs(dt_nu)<1e-4;
    s = dt_nu(small); % Small entries of dt_nu
    weight_R(small) = 1-s/2+s.^2/12-s.^4/720+s.^6/30240;
    weight_R(~small) = dt_nu(~small)./expm1(dt_nu(~small));
    U = weight_R.*R+(1-weight_R).*S;
end

function residual = endpoint_residual(dt_nu,R,S,dt,nu)
    % Trial moments must give the same collision frequency as dt_nu/dt.
    state = primitive_moments(endpoint_moments(dt_nu,R,S));
    residual = dt_nu-dt*nu(state(:,1),state(:,3));
end

function [q,c0,c1] = bgk_time_weights(dt_nu)
    % One-interval formula: f_new = q*f_old+c0*M_old+c1*M_new.
    % q = exp(-dt_nu); c1 = 1-(1-exp(-dt_nu))/dt_nu;
    % c0 = 1-q-c1. The Taylor expansion gives the limit near dt_nu=0.
    q = exp(-dt_nu);
    c1 = zeros(size(dt_nu));
    small = abs(dt_nu)<1e-4;
    s = dt_nu(small); % Small entries of dt_nu
    c1(small) = s/2-s.^2/6+s.^3/24-s.^4/120+s.^5/720;
    c1(~small) = 1+expm1(-dt_nu(~small))./dt_nu(~small);
    c0 = -expm1(-dt_nu)-c1;
end
