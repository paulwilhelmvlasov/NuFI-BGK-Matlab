% Copyright (C) 2026 Rostislav-Paul Wilhelm
% SPDX-License-Identifier: GPL-3.0-or-later
%
% Part of NuFI-BGK. See LICENSE for licensing details.
% Please cite the corresponding publication or software repository.

% dvm_boltzmann_bgk_variable.m
%
% Finite-volume discrete-velocity solver for
%
%   df/dt + v df/dx = nu(rho,T) * (M[f] - f)
%
% The VHS collision frequency is nu(rho,T) = rho*T^(1-omega_VHS)/mu_ref.
% The original constant-frequency test cases remain available.
%
% Spatial discretization:
%   second-order MUSCL finite volume with minmod limiter
%   SSP-RK2 time stepping for transport
%
% Collision:
%   local BGK relaxation with cell-dependent nu(rho,T)
%
%       f(t+dt,x,v) = M(x,v) + exp(-nu(x)*dt)*(f(t,x,v)-M(x,v))
%
% In the continuous BGK equation rho, u and T stay fixed during a
% collision-only substep, so the locally varying frequency is constant
% within that substep and the above integration is exact.
% The continuous Maxwellian and trapz quadrature are retained to match
% the NuFI prototype. Their moments do not match exactly on a finite
% velocity grid; consequently the discrete collision step is not strictly
% conservative, especially on very coarse velocity grids.
%
% Full time stepping:
%   Strang splitting
%
%       collision(dt/2)
%       transport(dt)
%       collision(dt/2)
%
% Test cases:
%   homogeneous_relaxation
%   free_streaming
%   shock_tube (original Habscheid case)
%   georgii_shock_tube (Sod case from Oblapenko et al., 2026)
%
% Georgii's reference is 1D in position and 3D in velocity, not 1D1V.
% DVM uses Strang splitting, unlike the NuFI characteristic integrator,
% so differences may reflect both the numerical methods and the model.

%clear
%close all
%clc


% ========================================================================
% test case
% ========================================================================

% test_case = 'homogeneous_relaxation';
% test_case = 'free_streaming';
% test_case = 'shock_tube';
test_case = 'georgii_shock_tube';


% ========================================================================
% numerical options
% ========================================================================

fv_order = 2;       % 1 = first-order upwind, 2 = MUSCL
CFL = 0.8;

make_movie = false;
movie_fps = 20;
plot_stride = 5;

save_solution = true;  % save .mat files for subsequent NuFI/DVM comparison
plot_results = true;
output_dir = pwd;

% Use the shared settings interface. NuFI's shock_tube is the Sod case here.
if exist('bgk_settings','var')
    if isfield(bgk_settings,'test_case')
        test_case = bgk_settings.test_case;
        if strcmp(test_case,'shock_tube'), test_case = 'georgii_shock_tube'; end
    end
    if isfield(bgk_settings,'plot_results'), plot_results = bgk_settings.plot_results; end
    if isfield(bgk_settings,'output_dir'), output_dir = bgk_settings.output_dir; end
    if isfield(bgk_settings,'save_solution'), save_solution = bgk_settings.save_solution; end
    if isfield(bgk_settings,'CFL'), CFL = bgk_settings.CFL; end
    if isfield(bgk_settings,'fv_order'), fv_order = bgk_settings.fv_order; end
end


% ========================================================================
% test-case definition
% ========================================================================

switch test_case

    % --------------------------------------------------------------------
    % homogeneous relaxation
    % --------------------------------------------------------------------

    case 'homogeneous_relaxation'

        nu = 1.0;
        bgk.mode = 'constant';
        bgk.nu_constant = nu;

        dt_target = 5e-2;
        Tend = 5.0;

        xL = 0.0;
        xR = 4*pi;
        Lx = xR-xL;

        Nx = 16;

        Nv = 256;
        vmax = 8.0;

        bc.type = 'periodic';

        u_beam = 1.5;
        T_beam = 0.5;

        f0 = @(x,v) ...
            0.5*maxwellian_1d(v,1.0,+u_beam,T_beam) ...
          + 0.5*maxwellian_1d(v,1.0,-u_beam,T_beam);

        rho_eq = 1.0;
        u_eq   = 0.0;
        T_eq   = T_beam + u_beam^2;

        M_eq = @(v) ...
            maxwellian_1d(v,rho_eq,u_eq,T_eq);

        f_exact = @(t,x,v) ...
            M_eq(v) + exp(-nu*t)*(f0(x,v)-M_eq(v));

        has_exact_solution = true;


    % --------------------------------------------------------------------
    % free streaming
    % --------------------------------------------------------------------

    case 'free_streaming'

        nu = 0.0;
        bgk.mode = 'constant';
        bgk.nu_constant = nu;

        dt_target = 5e-2;
        Tend = 5.0;

        xL = 0.0;
        xR = 4*pi;
        Lx = xR-xL;

        Nx = 256;

        Nv = 256;
        vmax = 6.0;

        bc.type = 'periodic';

        alpha = 0.1;
        wave_number = 0.5;

        rho_0 = 1.0;
        u_0   = 0.0;
        T_0   = 1.0;

        f0 = @(x,v) ...
            (1.0 + alpha*cos(wave_number*x)) ...
            .* maxwellian_1d(v,rho_0,u_0,T_0);

        f_exact = @(t,x,v) ...
            f0(xL + mod(x-v*t-xL,Lx),v);

        has_exact_solution = true;


    % --------------------------------------------------------------------
    % Habscheid shock tube
    % --------------------------------------------------------------------

    case 'shock_tube'

        Kn = 100;
        nu = 1/Kn;
        bgk.mode = 'constant';
        bgk.nu_constant = nu;

        dt_target = 8e-2;
        Tend = 0.3;

        xL = -2.0;
        xR =  2.0;
        Lx = xR-xL;

        Nx = 400;

        Nv = 22;
        vmax = 5.0;

        rho_L = 7.0;
        u_L   = 0.0;
        T_L   = 1.0;

        rho_R = 1.0;
        u_R   = 0.0;
        T_R   = 1.0;

        x_mid = 0.0;

        f0 = @(x,v) shock_initial( ...
            x,v,x_mid, ...
            rho_L,u_L,T_L, ...
            rho_R,u_R,T_R);

        bc.type = 'reservoir';

        bc.rho_L = rho_L;
        bc.u_L   = u_L;
        bc.T_L   = T_L;

        bc.rho_R = rho_R;
        bc.u_R   = u_R;
        bc.T_R   = T_R;

        has_exact_solution = false;


    % --------------------------------------------------------------------
    % Georgii Oblapenko et al. (2026), Section 5.1: Sod shock tube
    % --------------------------------------------------------------------

    case 'georgii_shock_tube'

        bgk.mode = 'vhs';
        bgk.mu_ref = 2e-2;
        bgk.omega = 0.5;

        dt_target = 8e-2;
        Tend = 0.08;

        xL = 0.0;
        xR = 1.0;
        Lx = xR-xL;

        Nx = 400;
        Nv = 22;  % NuFI comparison: 88; Georgii uses 22 per velocity direction
        vmax = 5.0;

        rho_L = 1.0;
        u_L   = 0.0;
        T_L   = 1.0;

        rho_R = 1.0/8.0;
        u_R   = 0.0;
        T_R   = 4.0/5.0;

        x_mid = 0.5;

        f0 = @(x,v) shock_initial( ...
            x,v,x_mid,rho_L,u_L,T_L,rho_R,u_R,T_R);

        bc.type = 'reservoir';
        bc.rho_L = rho_L;
        bc.u_L   = u_L;
        bc.T_L   = T_L;
        bc.rho_R = rho_R;
        bc.u_R   = u_R;
        bc.T_R   = T_R;

        has_exact_solution = false;


    otherwise

        error('Unknown test case.')

end


% ========================================================================
% grids
% ========================================================================

% Shared numerical parameters, after the test-case defaults.
if exist('bgk_settings','var')
    if isfield(bgk_settings,'Nx'), Nx = bgk_settings.Nx; end
    if isfield(bgk_settings,'Nv'), Nv = bgk_settings.Nv; end
    if isfield(bgk_settings,'vmax'), vmax = bgk_settings.vmax; end
    if isfield(bgk_settings,'Tend'), Tend = bgk_settings.Tend; end
    if isfield(bgk_settings,'dt'), dt_target = bgk_settings.dt; end
    if strcmp(bgk.mode,'vhs')
        if isfield(bgk_settings,'mu_ref'), bgk.mu_ref = bgk_settings.mu_ref; end
        if isfield(bgk_settings,'omega'), bgk.omega = bgk_settings.omega; end
    end
end

dx = Lx/Nx;

x = xL + ((1:Nx)-0.5)*dx;

v = linspace(-vmax,vmax,Nv);
dv = v(2)-v(1);

[X,V] = ndgrid(x,v);


% ========================================================================
% time step
% ========================================================================

v_transport = max(abs(v));

if v_transport > 0
    dt_cfl = CFL*dx/v_transport;
else
    dt_cfl = inf;
end

dt_max = min(dt_target,dt_cfl);

nsteps = ceil(Tend/dt_max);
dt = Tend/nsteps;

times = (0:nsteps)*dt;

fprintf('Test case          : %s\n',test_case)
fprintf('Nx                 : %d\n',Nx)
fprintf('Nv                 : %d\n',Nv)
fprintf('vmax               : %.6f\n',vmax)
if strcmp(bgk.mode,'vhs')
    fprintf('nu(rho,T) = rho*T^(1-omega)/mu_ref\n')
    fprintf('mu_ref             : %.6e\n',bgk.mu_ref)
    fprintf('omega_VHS          : %.6f\n',bgk.omega)
else
    fprintf('constant nu        : %.6e\n',bgk.nu_constant)
end
fprintf('target dt          : %.6e\n',dt_target)
fprintf('transport CFL dt   : %.6e\n',dt_cfl)
fprintf('actual dt          : %.6e\n',dt)
fprintf('number of steps    : %d\n',nsteps)
fprintf('max CFL            : %.6f\n',v_transport*dt/dx)
fprintf('\n')


% ========================================================================
% initial condition
% ========================================================================

f = f0(X,V);

[rho,momentum,energy,u,T] = moments_from_f(f,v);
p = rho.*T;

if any(rho <= 0)
    error('Initial density is non-positive.')
end

if any(T <= 0)
    error('Initial temperature is non-positive.')
end

nu_local = bgk_frequency(rho,T,bgk);


% ========================================================================
% shock sanity check
% ========================================================================

if strcmp(test_case,'shock_tube') || strcmp(test_case,'georgii_shock_tube')

    fprintf('Initial far-left state:\n')
    fprintf('  rho = %.15e\n',rho(1))
    fprintf('  u   = %.15e\n',u(1))
    fprintf('  T   = %.15e\n',T(1))
    fprintf('  p   = %.15e\n',p(1))
    fprintf('\n')

    fprintf('Initial far-right state:\n')
    fprintf('  rho = %.15e\n',rho(end))
    fprintf('  u   = %.15e\n',u(end))
    fprintf('  T   = %.15e\n',T(end))
    fprintf('  p   = %.15e\n',p(end))
    fprintf('\n')

end


% ========================================================================
% exact-solution diagnostics
% ========================================================================

if has_exact_solution

    f_exact_n = f_exact(0,X,V);

    f_error_hist = zeros(nsteps+1,1);
    f_error_hist(1) = relative_phase_l2_error( ...
        f,f_exact_n,v,dx);

    [mass0,momentum0,energy0] = ...
        global_invariants(f,v,dx);

    mass_error_hist = zeros(nsteps+1,1);
    momentum_error_hist = zeros(nsteps+1,1);
    energy_error_hist = zeros(nsteps+1,1);

end


% ========================================================================
% homogeneous relaxation diagnostic
% ========================================================================

if strcmp(test_case,'homogeneous_relaxation')

    M_eq_grid = repmat(M_eq(v),Nx,1);

    neq_norm0 = phase_l2_norm( ...
        f-M_eq_grid,v,dx);

    relaxation_num = zeros(nsteps+1,1);
    relaxation_exact = exp(-nu*times(:));

    relaxation_num(1) = 1.0;

end


% ========================================================================
% free-streaming density diagnostic
% ========================================================================

if strcmp(test_case,'free_streaming')

    rho_error_hist = zeros(nsteps+1,1);

end


% ========================================================================
% figure
% ========================================================================

if plot_results
fig = figure(2);


% ========================================================================
% homogeneous relaxation plots
% ========================================================================

if strcmp(test_case,'homogeneous_relaxation')

    tiledlayout(2,2)

    nexttile(1)

    f_exact_line = f_exact(0,x(1),v);

    h_f = plot(v,f(1,:),'LineWidth',1.5);
    hold on
    h_f_exact = plot(v,f_exact_line,'--','LineWidth',1.5);
    plot(v,M_eq(v),':','LineWidth',1.5);

    xlabel('v')
    ylabel('f')
    title('Distribution function')
    legend('DVM-FV','exact','equilibrium')
    grid on


    nexttile(2)

    h_f_error = semilogy(nan,nan,'LineWidth',1.5);

    xlabel('time')
    ylabel('relative L^2 error')
    title('Error against exact solution')
    grid on


    nexttile(3)

    h_relax = semilogy(nan,nan,'LineWidth',1.5);
    hold on
    semilogy(times,relaxation_exact,'--','LineWidth',1.5);

    xlabel('time')
    ylabel('||f-M|| / ||f_0-M||')
    title('BGK relaxation')
    legend('DVM-FV','exp(-\nu t)')
    grid on


    nexttile(4)

    h_mass = semilogy(nan,nan,'LineWidth',1.5);
    hold on
    h_momentum = semilogy(nan,nan,'LineWidth',1.5);
    h_energy = semilogy(nan,nan,'LineWidth',1.5);

    xlabel('time')
    ylabel('error')
    title('Global conservation')
    legend('mass','momentum','energy')
    grid on


% ========================================================================
% free-streaming plots
% ========================================================================

elseif strcmp(test_case,'free_streaming')

    tiledlayout(2,2)

    nexttile(1)

    h_f = surf(X,V,f);

    view(2)
    shading interp
    colorbar

    xlabel('x')
    ylabel('v')
    title('Free streaming')
    xlim([xL xR])
    ylim([-4 4])


    nexttile(2)

    rho_exact = conservative_moments( ...
        f_exact(0,X,V),v);

    h_rho = plot(x,rho,'LineWidth',1.5);
    hold on
    h_rho_exact = plot(x,rho_exact,'--','LineWidth',1.5);

    xlabel('x')
    ylabel('\rho')
    title('Density')
    legend('DVM-FV','exact')
    grid on


    nexttile(3)

    h_f_error = semilogy(nan,nan,'LineWidth',1.5);
    hold on
    h_rho_error = semilogy(nan,nan,'LineWidth',1.5);

    xlabel('time')
    ylabel('relative L^2 error')
    title('Error against exact solution')
    legend('f','\rho')
    grid on


    nexttile(4)

    h_mass = semilogy(nan,nan,'LineWidth',1.5);
    hold on
    h_momentum = semilogy(nan,nan,'LineWidth',1.5);
    h_energy = semilogy(nan,nan,'LineWidth',1.5);

    xlabel('time')
    ylabel('error')
    title('Global conservation')
    legend('mass','momentum','energy')
    grid on


% ========================================================================
% shock-tube plots
% ========================================================================

else

    tiledlayout(2,3)

    % phase space
    nexttile(1)

    h_f = surf(X,V,f);

    view(2)
    shading interp
    colorbar

    xlabel('x')
    ylabel('v')
    title('Shock tube, t = 0')
    xlim([xL xR])
    ylim([-vmax vmax])


    % density
    nexttile(2)

    h_rho = plot(x,rho,'LineWidth',1.5);

    xlabel('x')
    ylabel('\rho')
    title('Density')
    xlim([xL xR])
    ylim([0 1.1*max([rho_L rho_R])])
    grid on


    % velocity
    nexttile(3)

    h_u = plot(x,u,'LineWidth',1.5);

    xlabel('x')
    ylabel('u')
    title('Bulk velocity')
    xlim([xL xR])
    grid on


    % temperature
    nexttile(4)

    h_T = plot(x,T,'LineWidth',1.5);

    xlabel('x')
    ylabel('T')
    title('Temperature')
    xlim([xL xR])
    grid on


    % pressure
    nexttile(5)

    h_p = plot(x,p,'LineWidth',1.5);

    xlabel('x')
    ylabel('p')
    title('Pressure')
    xlim([xL xR])
    ylim([0 1.1*max([rho_L*T_L rho_R*T_R])])
    grid on


    % local collision frequency
    nexttile(6)

    h_nu = plot(x,nu_local,'LineWidth',1.5);

    xlabel('x')
    ylabel('\nu')
    title('Local collision frequency')
    xlim([xL xR])
    grid on

end


end % plot_results

% ========================================================================
% movie
% ========================================================================

if plot_results && make_movie

    movie_filename = sprintf('dvm_fv_%s.avi',test_case);

    video = VideoWriter( ...
        movie_filename,'Motion JPEG AVI');

    video.FrameRate = movie_fps;
    video.Quality = 95;

    open(video);

    drawnow
    writeVideo(video,getframe(fig));

end


% ========================================================================
% main time loop
% ========================================================================

for n = 1:nsteps

    % --------------------------------------------------------------------
    % Strang splitting
    % --------------------------------------------------------------------

    f = collision_step(f,v,bgk,0.5*dt);

    f = transport_step_ssprk2( ...
        f,v,dx,dt,bc,fv_order);

    f = collision_step(f,v,bgk,0.5*dt);


    % --------------------------------------------------------------------
    % moments
    % --------------------------------------------------------------------

    [rho,momentum,energy,u,T] = ...
        moments_from_f(f,v);

    p = rho.*T;

    if any(rho <= 0)
        error('Non-positive density at step %d.',n)
    end

    if any(T <= 0)
        error('Non-positive temperature at step %d.',n)
    end

    nu_local = bgk_frequency(rho,T,bgk);


    % ====================================================================
    % exact-solution diagnostics
    % ====================================================================

    if has_exact_solution

        f_exact_n = f_exact(times(n+1),X,V);

        f_error_hist(n+1) = ...
            relative_phase_l2_error( ...
                f,f_exact_n,v,dx);

        [mass_n,momentum_n,energy_n] = ...
            global_invariants(f,v,dx);

        mass_error_hist(n+1) = ...
            abs(mass_n-mass0)/abs(mass0);

        if abs(momentum0) > 1e-14

            momentum_error_hist(n+1) = ...
                abs(momentum_n-momentum0) ...
                / abs(momentum0);

        else

            momentum_error_hist(n+1) = ...
                abs(momentum_n-momentum0);

        end

        energy_error_hist(n+1) = ...
            abs(energy_n-energy0)/abs(energy0);

    end


    % --------------------------------------------------------------------
    % homogeneous relaxation
    % --------------------------------------------------------------------

    if strcmp(test_case,'homogeneous_relaxation')

        relaxation_num(n+1) = ...
            phase_l2_norm( ...
                f-M_eq_grid,v,dx) ...
            / neq_norm0;

    end


    % --------------------------------------------------------------------
    % free-streaming density error
    % --------------------------------------------------------------------

    if strcmp(test_case,'free_streaming')

        rho_exact = conservative_moments( ...
            f_exact_n,v);

        rho_error_hist(n+1) = ...
            sqrt( ...
                dx*sum((rho-rho_exact).^2) ...
                / (dx*sum(rho_exact.^2)) );

    end


    % ====================================================================
    % plot update
    % ====================================================================

    update_plot = ...
        mod(n,plot_stride)==0 || n==nsteps;

    if plot_results && update_plot

        % ---------------------------------------------------------------
        % homogeneous relaxation
        % ---------------------------------------------------------------

        if strcmp(test_case,'homogeneous_relaxation')

            set(h_f,'YData',f(1,:))

            set(h_f_exact,'YData', ...
                f_exact(times(n+1),x(1),v))

            set(h_f_error, ...
                'XData',times(1:n+1), ...
                'YData',max(f_error_hist(1:n+1),eps))

            set(h_relax, ...
                'XData',times(1:n+1), ...
                'YData',relaxation_num(1:n+1))

            set(h_mass, ...
                'XData',times(1:n+1), ...
                'YData',max(mass_error_hist(1:n+1),eps))

            set(h_momentum, ...
                'XData',times(1:n+1), ...
                'YData',max(momentum_error_hist(1:n+1),eps))

            set(h_energy, ...
                'XData',times(1:n+1), ...
                'YData',max(energy_error_hist(1:n+1),eps))

            title(h_f.Parent, ...
                sprintf('Distribution function, t = %.3f', ...
                times(n+1)))


        % ---------------------------------------------------------------
        % free streaming
        % ---------------------------------------------------------------

        elseif strcmp(test_case,'free_streaming')

            set(h_f,'ZData',f)

            set(h_rho,'YData',rho)
            set(h_rho_exact,'YData',rho_exact)

            set(h_f_error, ...
                'XData',times(1:n+1), ...
                'YData',max(f_error_hist(1:n+1),eps))

            set(h_rho_error, ...
                'XData',times(1:n+1), ...
                'YData',max(rho_error_hist(1:n+1),eps))

            set(h_mass, ...
                'XData',times(1:n+1), ...
                'YData',max(mass_error_hist(1:n+1),eps))

            set(h_momentum, ...
                'XData',times(1:n+1), ...
                'YData',max(momentum_error_hist(1:n+1),eps))

            set(h_energy, ...
                'XData',times(1:n+1), ...
                'YData',max(energy_error_hist(1:n+1),eps))

            title(h_f.Parent, ...
                sprintf('Free streaming, t = %.3f', ...
                times(n+1)))


        % ---------------------------------------------------------------
        % shock tube
        % ---------------------------------------------------------------

        else

            set(h_f,'ZData',f)

            set(h_rho,'YData',rho)
            set(h_u,'YData',u)
            set(h_T,'YData',T)
            set(h_p,'YData',p)
            set(h_nu,'YData',nu_local)

            title(h_f.Parent, ...
                sprintf('Shock tube, t = %.3f', ...
                times(n+1)))

        end

        drawnow

        if plot_results && make_movie
            writeVideo(video,getframe(fig));
        end

    end

end


% ========================================================================
% close movie
% ========================================================================

if plot_results && make_movie

    close(video);

    fprintf('\nMovie written to %s\n',movie_filename)

end


% ========================================================================
% final diagnostics
% ========================================================================

fprintf('\nFinal time t = %.6f\n',times(end))

if has_exact_solution

    fprintf('relative f error   = %.6e\n', ...
        f_error_hist(end))

    fprintf('mass error         = %.6e\n', ...
        mass_error_hist(end))

    fprintf('momentum error     = %.6e\n', ...
        momentum_error_hist(end))

    fprintf('energy error       = %.6e\n', ...
        energy_error_hist(end))

end


if strcmp(test_case,'homogeneous_relaxation')

    fprintf('numerical relaxation = %.6e\n', ...
        relaxation_num(end))

    fprintf('exact relaxation     = %.6e\n', ...
        relaxation_exact(end))

elseif strcmp(test_case,'free_streaming')

    fprintf('density error       = %.6e\n', ...
        rho_error_hist(end))

elseif strcmp(test_case,'shock_tube') || strcmp(test_case,'georgii_shock_tube')

    fprintf('rho range = [%.6e, %.6e]\n', ...
        min(rho),max(rho))

    fprintf('u range   = [%.6e, %.6e]\n', ...
        min(u),max(u))

    fprintf('T range   = [%.6e, %.6e]\n', ...
        min(T),max(T))

    fprintf('p range   = [%.6e, %.6e]\n', ...
        min(p),max(p))

    fprintf('nu range = [%.6e, %.6e]\n', ...
        min(nu_local),max(nu_local))

end


% ========================================================================
% save final reference solution
% ========================================================================

if save_solution

    filename = sprintf( ...
        'dvm_fv_%s_Nx%d_Nv%d.mat', ...
        test_case,Nx,Nv);

    filename = fullfile(output_dir,filename);
    if strcmp(test_case,'georgii_shock_tube') || strcmp(test_case,'shock_tube')
        left_state = [rho_L,u_L,T_L];
        right_state = [rho_R,u_R,T_R];
    else
        left_state = []; right_state = [];
    end
    save(filename, ...
        'x','v','f', ...
        'rho','u','T','p', ...
        'bgk','nu_local','dt','Tend','Nx','Nv','vmax', ...
        'dt_target','dt_cfl','CFL','fv_order','times','test_case','xL','xR', ...
        'left_state','right_state');

    fprintf('Saved solution to %s\n',filename)

end


% ========================================================================
% exact BGK collision step
% ========================================================================

function f = collision_step(f,v,bgk,dt)

    if dt==0
        return
    end

    if strcmp(bgk.mode,'constant') && bgk.nu_constant==0
        return
    end

    [rho,~,~,u,T] = moments_from_f(f,v);

    if any(rho <= 0) || any(T <= 0)
        error('Non-positive density or temperature in collision step.')
    end

    nu_local = bgk_frequency(rho,T,bgk);
    M = maxwellian_1d(v,rho,u,T);
    q = exp(-nu_local*dt);

    f = M + q.*(f-M);

end


% ========================================================================
% collision frequency
% ========================================================================

function nu_local = bgk_frequency(rho,T,bgk)

    if strcmp(bgk.mode,'vhs')
        nu_local = rho.*T.^(1-bgk.omega)/bgk.mu_ref;
    elseif strcmp(bgk.mode,'constant')
        nu_local = bgk.nu_constant*ones(size(rho));
    else
        error('Unknown BGK collision-frequency model.')
    end

end


% ========================================================================
% SSP-RK2 finite-volume transport
% ========================================================================

function f_new = transport_step_ssprk2( ...
    f,v,dx,dt,bc,fv_order)

    k1 = transport_rhs( ...
        f,v,dx,bc,fv_order);

    f1 = f + dt*k1;

    k2 = transport_rhs( ...
        f1,v,dx,bc,fv_order);

    f_new = 0.5*f ...
          + 0.5*(f1 + dt*k2);

end


% ========================================================================
% finite-volume transport operator
% ========================================================================

function rhs = transport_rhs( ...
    f,v,dx,bc,fv_order)

    [Nx,Nv] = size(f);

    vp = max(v,0);
    vm = min(v,0);


    % ====================================================================
    % periodic boundaries
    % ====================================================================

    if strcmp(bc.type,'periodic')

        if fv_order==1

            slope = zeros(size(f));

        elseif fv_order==2

            df_left = ...
                f-circshift(f,1,1);

            df_right = ...
                circshift(f,-1,1)-f;

            slope = minmod(df_left,df_right);

        else

            error('fv_order must be 1 or 2.')

        end

        f_left = f + 0.5*slope;

        f_right = circshift( ...
            f-0.5*slope,-1,1);

        flux_right = ...
            f_left.*vp + f_right.*vm;

        flux_left = circshift( ...
            flux_right,1,1);

        rhs = -(flux_right-flux_left)/dx;


    % ====================================================================
    % reservoir / kinetic inflow boundaries
    % ====================================================================

    elseif strcmp(bc.type,'reservoir')

        M_L = maxwellian_1d( ...
            v,bc.rho_L,bc.u_L,bc.T_L);

        M_R = maxwellian_1d( ...
            v,bc.rho_R,bc.u_R,bc.T_R);

        ghost_L = f(1,:);
        ghost_R = f(end,:);

        incoming_L = v > 0;
        incoming_R = v < 0;

        ghost_L(incoming_L) = M_L(incoming_L);
        ghost_R(incoming_R) = M_R(incoming_R);


        if fv_order==1

            slope = zeros(size(f));

        elseif fv_order==2

            f_ext = [ghost_L; f; ghost_R];

            df_left = ...
                f_ext(2:Nx+1,:) ...
              - f_ext(1:Nx,:);

            df_right = ...
                f_ext(3:Nx+2,:) ...
              - f_ext(2:Nx+1,:);

            slope = minmod(df_left,df_right);

        else

            error('fv_order must be 1 or 2.')

        end


        f_left = zeros(Nx+1,Nv);
        f_right = zeros(Nx+1,Nv);

        f_left(1,:) = ghost_L;
        f_right(1,:) = ...
            f(1,:) - 0.5*slope(1,:);

        f_left(2:Nx,:) = ...
            f(1:Nx-1,:) ...
            + 0.5*slope(1:Nx-1,:);

        f_right(2:Nx,:) = ...
            f(2:Nx,:) ...
            - 0.5*slope(2:Nx,:);

        f_left(Nx+1,:) = ...
            f(Nx,:) + 0.5*slope(Nx,:);

        f_right(Nx+1,:) = ghost_R;

        flux = ...
            f_left.*vp ...
          + f_right.*vm;

        rhs = -( ...
            flux(2:Nx+1,:) ...
          - flux(1:Nx,:) )/dx;

    else

        error('Unknown boundary type.')

    end

end


% ========================================================================
% minmod limiter
% ========================================================================

function value = minmod(a,b)

    value = 0.5*(sign(a)+sign(b)) ...
        .* min(abs(a),abs(b));

end


% ========================================================================
% shock initial condition
% ========================================================================

function f = shock_initial( ...
    x,v,x_mid, ...
    rho_L,u_L,T_L, ...
    rho_R,u_R,T_R)

    M_L = maxwellian_1d( ...
        v,rho_L,u_L,T_L);

    M_R = maxwellian_1d( ...
        v,rho_R,u_R,T_R);

    f = (x < x_mid).*M_L ...
      + (x >= x_mid).*M_R;

end


% ========================================================================
% Maxwellian
% ========================================================================

function M = maxwellian_1d(v,rho,u,T)

    M = rho./sqrt(2*pi*T) ...
        .* exp(-0.5*(v-u).^2./T);

end


% ========================================================================
% moments
% ========================================================================

function [rho,momentum,energy] = ...
    conservative_moments(f,v)

    rho = trapz(v,f,2);

    momentum = trapz(v,f.*v,2);

    energy = 0.5*trapz(v,f.*v.^2,2);

end


function [rho,momentum,energy,u,T] = ...
    moments_from_f(f,v)

    [rho,momentum,energy] = ...
        conservative_moments(f,v);

    u = momentum./rho;

    T = 2*energy./rho-u.^2;

end


% ========================================================================
% global invariants
% ========================================================================

function [mass,momentum,energy] = ...
    global_invariants(f,v,dx)

    [rho,momentum_density,energy_density] = ...
        conservative_moments(f,v);

    mass = dx*sum(rho);

    momentum = dx*sum(momentum_density);

    energy = dx*sum(energy_density);

end


% ========================================================================
% L2 diagnostics
% ========================================================================

function value = phase_l2_norm(f,v,dx)

    velocity_integral = trapz(v,f.^2,2);

    value = sqrt( ...
        dx*sum(velocity_integral));

end


function error = relative_phase_l2_error( ...
    f,f_exact,v,dx)

    error = ...
        phase_l2_norm(f-f_exact,v,dx) ...
        / phase_l2_norm(f_exact,v,dx);

end