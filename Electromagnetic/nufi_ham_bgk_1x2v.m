% Copyright (C) 2026 Rostislav-Paul Wilhelm
% SPDX-License-Identifier: GPL-3.0-or-later
%
% Part of NuFI-BGK. See LICENSE for licensing details.
% Please cite the corresponding publication or software repository.

% 1x2v non-relativistic Numerical Flow Iteration (NuFI-HAM) with
% species-wise Bhatnagar-Gross-Krook (BGK) collisions.
% Strang composition: H_E(dt/2), H_B(dt/2), H_f(dt), H_B(dt/2), H_E(dt/2).
% Exact Fourier integration of the collisionless H_f current, starting
% from the OLD COLLISIONAL distribution. The new distribution is obtained
% by exponential BGK integration with trapezoidal frequency and linear M.
% Field and macroscopic histories plus the latest cubic restart per species
% are stored; no phase-space history. Restarts shorten backward reconstruction.
% Optional Gauss projection after the moment solve preserves the distribution
% and the mean electric field. Unprojected arrival fields are retained for reconstruction.
% Periodic x, non-relativistic velocity, c = epsilon_0 = 1.
% Optional bgk_settings overrides the defaults below. Clear bgk_settings
% to restore them. The default is a single electron species with fixed ions.

% Physical and numerical parameters. Edit these directly for standalone runs.
test_case = 'filamentation';   % 'filamentation' or 'smooth'
q = -1;
m = 1;
Lx = 2*pi/0.2;
Ex_mean0 = 0;
rho_background = [];           % []: uniform neutralising background

collision_model = 'none';       % 'vhs', 'constant', or 'none'
mu_ref = 0.3;
omega = 0.5;
nu_constant = 1;

Nx = 32;
Nu = 32;
Nv = 32;
dt = 0.05;
Tend = 50;
interp_method = 'spline';
tol = 1e-11;
max_iter = 300;
relaxation_factor = 1;
nt_restart = 10;             % Restart every nt_restart steps; 0 or Inf disables.
gauss_clean = true;         % Project Ex onto Gauss's law after each time step.

plot_results = true;
nt_plot = 1;
verbose = true;
save_solution = false;
output_dir = '.';

% Select the test case before applying other external overrides.
if exist('bgk_settings','var') && isfield(bgk_settings,'test_case')
    test_case = bgk_settings.test_case;
end
switch test_case
    case 'smooth'
        umin = -1.5; umax = 1.5;
        vmin = -1.5; vmax = 1.5;
    case 'filamentation'
        Lx = 2*pi/2;
        umin = -1; umax = 1;
        vmin = -1.2; vmax = 1.2;
    otherwise
        error('Unknown test_case: %s',test_case)
end

% Only supplied fields override the standalone defaults.
if exist('bgk_settings','var')
    if isfield(bgk_settings,'Nx'), Nx = bgk_settings.Nx; end
    if isfield(bgk_settings,'Nu'), Nu = bgk_settings.Nu; end
    if isfield(bgk_settings,'Nv'), Nv = bgk_settings.Nv; end
    if isfield(bgk_settings,'dt'), dt = bgk_settings.dt; end
    if isfield(bgk_settings,'Tend'), Tend = bgk_settings.Tend; end
    if isfield(bgk_settings,'interp_method'), interp_method = bgk_settings.interp_method; end
    if isfield(bgk_settings,'collision_model'), collision_model = bgk_settings.collision_model; end
    if isfield(bgk_settings,'mu_ref'), mu_ref = bgk_settings.mu_ref; end
    if isfield(bgk_settings,'omega'), omega = bgk_settings.omega; end
    if isfield(bgk_settings,'nu_constant'), nu_constant = bgk_settings.nu_constant; end
    if isfield(bgk_settings,'tol'), tol = bgk_settings.tol; end
    if isfield(bgk_settings,'max_iter'), max_iter = bgk_settings.max_iter; end
    if isfield(bgk_settings,'relaxation_factor'), relaxation_factor = bgk_settings.relaxation_factor; end
    if isfield(bgk_settings,'nt_restart'), nt_restart = bgk_settings.nt_restart; end
    if isfield(bgk_settings,'gauss_clean'), gauss_clean = bgk_settings.gauss_clean; end
    if isfield(bgk_settings,'plot_results'), plot_results = bgk_settings.plot_results; end
    if isfield(bgk_settings,'nt_plot'), nt_plot = bgk_settings.nt_plot; end
    if isfield(bgk_settings,'verbose'), verbose = bgk_settings.verbose; end
    if isfield(bgk_settings,'save_solution'), save_solution = bgk_settings.save_solution; end
    if isfield(bgk_settings,'output_dir'), output_dir = bgk_settings.output_dir; end
    if isfield(bgk_settings,'q'), q = bgk_settings.q; end
    if isfield(bgk_settings,'m'), m = bgk_settings.m; end
    if isfield(bgk_settings,'Ex_mean0'), Ex_mean0 = bgk_settings.Ex_mean0; end
    if isfield(bgk_settings,'rho_background'), rho_background = bgk_settings.rho_background; end
    if isfield(bgk_settings,'Lx'), Lx = bgk_settings.Lx; end
    if isfield(bgk_settings,'umin'), umin = bgk_settings.umin; end
    if isfield(bgk_settings,'umax'), umax = bgk_settings.umax; end
    if isfield(bgk_settings,'vmin'), vmin = bgk_settings.vmin; end
    if isfield(bgk_settings,'vmax'), vmax = bgk_settings.vmax; end
end

dx = Lx/Nx;
requested_dt = dt;
nsteps = max(1,ceil(Tend/dt-1e-12));
dt = Tend/nsteps; times = (0:nsteps)*dt;
x = (0:Nx-1)'*dx;
k = (2*pi/Lx)*[0:floor((Nx-1)/2),-floor(Nx/2):-1]';
% Fourier derivative of real nodal data: the even-grid Nyquist derivative
% is set to zero (the derivative of the real Nyquist cosine at the nodes).
ik = 1i*k;
if mod(Nx,2)==0, ik(Nx/2+1)=0; end

% Initial distribution and transverse fields. T denotes velocity variance,
% i.e. M = rho/(2*pi*T)*exp(-|v-u|^2/(2*T)) in two velocity dimensions.
k0 = 2*pi/Lx;
switch test_case
    case 'smooth'
        f0 = @(X,U,V) (1+0.05*cos(k0*X)).*normal_1d(U,0,0.12^2) ...
            .*(0.5*normal_1d(V,0.35,0.12^2*(1+0.2*cos(k0*X))) ...
              +0.5*normal_1d(V,-0.35,0.12^2*(1+0.2*cos(k0*X))));
        Ey0 = @(X) 0.01*sin(k0*X);
        Bz0 = @(X) 0.01*cos(k0*X);
    case 'filamentation'
        % Paul & Fabio magnetic two-stream instability (nufi_ham_1x2v.cpp).
        v_beam = 0.4;
        vth = 0.1;
        T_beam = vth^2; % assuming vth is the per-direction standard deviation
        f0 = @(X,U,V) normal_1d(U,0,T_beam) ...
            .*0.5.*(normal_1d(V,v_beam,T_beam)+normal_1d(V,-v_beam,T_beam));
        Ey0 = @(X) zeros(size(X));
        Bz0 = @(X) 1e-3*sin(k0*X);
end
if exist('bgk_settings','var')
    if isfield(bgk_settings,'f0'), f0 = bgk_settings.f0; end
    if isfield(bgk_settings,'Ey0'), Ey0 = bgk_settings.Ey0; end
    if isfield(bgk_settings,'Bz0'), Bz0 = bgk_settings.Bz0; end
end

% Optional multispecies configuration: bgk_settings.species is a struct
% array with fields q,m,Nu,Nv,umin,umax,vmin,vmax,f0,collision_model,
% mu_ref,omega,nu_constant. Each species has its own velocity quadrature
% and moments. Collisions conserve each species' moments separately.
if exist('bgk_settings','var') && isfield(bgk_settings,'species')
    species_parameters = bgk_settings.species;
else
    species_parameters = struct('q',q,'m',m, ...
        'Nu',Nu,'Nv',Nv,'umin',umin,'umax',umax, ...
        'vmin',vmin,'vmax',vmax,'f0',f0, ...
        'collision_model',collision_model,'mu_ref',mu_ref, ...
        'omega',omega,'nu_constant',nu_constant);
end
ns = numel(species_parameters); species = cell(1,ns);

% Field history: [Ex,Ey,Bz] at physical time levels. Bstar is the common
% magnetic stage Bz^n-dt/2*d_x Ey^n used in BOTH magnetic half-steps.
field_history = zeros(Nx,3,nsteps+1);
Bstar_history = zeros(Nx,nsteps);
field_pp = cell(nsteps+1,3); stage_pp = cell(nsteps,1);
% field_pp: physical fields after optional cleaning, used at departure.
% arrival_field_pp: fields before cleaning, used in the final electric
% half-step of the preceding characteristic map.
arrival_field_pp = cell(nsteps+1,3);
Ex_before_cleaning = zeros(Nx,nsteps+1);
charge = zeros(Nx,1);
iterations = zeros(nsteps,ns); nonlinear_residual = zeros(nsteps,ns);
moment_defect = zeros(nsteps,ns); max_dt_nu = zeros(nsteps+1,ns);
mass = zeros(nsteps+1,ns); kinetic_energy = zeros(nsteps+1,ns);
electric_energy = zeros(nsteps+1,2); magnetic_energy = zeros(nsteps+1,1);
gauss_error = zeros(nsteps+1,1); net_charge = zeros(nsteps+1,1);
gauss_error_before = zeros(nsteps+1,1);
gauss_correction = zeros(nsteps+1,1); % L2 norm of the change to Ex.

for s = 1:ns
    sp = species_parameters(s);
    switch sp.collision_model
        case 'vhs'
            sp.nu = @(rho,T) rho.*T.^(1-sp.omega)/sp.mu_ref;
            sp.collisionless = false;
        case 'constant'
            sp.nu = @(rho,T) sp.nu_constant+zeros(size(rho));
            sp.collisionless = sp.nu_constant==0;
        case 'none'
            sp.nu = @(rho,T) zeros(size(rho));
            sp.collisionless = true;
        otherwise
            error('Unknown collision_model: %s',sp.collision_model)
    end
    % Composite midpoint velocity quadrature, as in rho.hpp. Flatten the
    % two velocity axes into columns so each matrix is Nx by Nu*Nv.
    du = (sp.umax-sp.umin)/sp.Nu; dv = (sp.vmax-sp.vmin)/sp.Nv;
    u = sp.umin+((0:sp.Nu-1)+0.5)*du;
    v = sp.vmin+((0:sp.Nv-1)+0.5)*dv;
    [U,V] = ndgrid(u,v); sp.u = U(:)'; sp.v = V(:)';
    % Latest restart: MATLAB history index and nodal distribution values.
    % The restart grid is exactly the midpoint quadrature grid.
    sp.restart_index = 1; sp.restart_values = [];
    sp.du = du; sp.dv = dv;
    sp.X = repmat(x,1,numel(U));
    sp.U = repmat(sp.u,Nx,1); sp.V = repmat(sp.v,Nx,1);
    % Columns integrate (rho,jx,jy,Ekin), with Ekin = integral |v|^2 f/2.
    sp.weights = du*dv*[ones(numel(U),1),sp.u',sp.v',0.5*(sp.u'.^2+sp.v'.^2)];
    sp.current_weights = sp.q*du*dv;
    % Fourier kernel K(k,u) = integral_0^dt exp(-i*k*u*s) ds.
    % Use the centred sinc expression; the zero-mode limit is dt.
    phase = dt*(k*sp.u);
    sp.kernel = dt*ones(size(phase));
    nonzero = phase~=0;
    half_phase = 0.5*phase(nonzero);
    sp.kernel(nonzero) = dt*exp(-1i*half_phase).*sin(half_phase)./half_phase;
    % Macroscopic history columns: rho, ux, uy, T.
    sp.history = zeros(Nx,4,nsteps+1); sp.moment_pp = cell(nsteps+1,4);
    U0 = sp.f0(sp.X,sp.U,sp.V)*sp.weights;
    P0 = primitive_moments(U0);
    sp.history(:,:,1) = P0;
    sp.moment_pp(1,:) = interpolate_columns(x,P0,Lx,interp_method);
    charge = charge+sp.q*P0(:,1);
    mass(1,s) = dx*sum(P0(:,1));
    kinetic_energy(1,s) = sp.m*dx*sum(U0(:,4));
    max_dt_nu(1,s) = dt*max(sp.nu(P0(:,1),P0(:,4)));
    species{s} = sp;
end

% Initialise Ex from Gauss's law, preserving a user-specified mean Ex.
% If no fixed background is supplied, use a neutralising uniform charge.
if isempty(rho_background), rho_background = -mean(charge); end
if isa(rho_background,'function_handle'), rho_background = rho_background(x); end
charge = charge+rho_background;
charge_hat = fft(charge); Ex_hat = zeros(Nx,1);
Ex_hat(ik~=0) = charge_hat(ik~=0)./ik(ik~=0);
Ex_hat(1) = Nx*Ex_mean0;
Ex = real(ifft(Ex_hat)); Ey = Ey0(x)+zeros(Nx,1); Bz = Bz0(x)+zeros(Nx,1);
field_history(:,:,1) = [Ex,Ey,Bz];
field_pp(1,:) = interpolate_columns(x,[Ex,Ey,Bz],Lx,interp_method);
arrival_field_pp(1,:) = field_pp(1,:);
Ex_before_cleaning(:,1) = Ex;
electric_energy(1,:) = 0.5*dx*sum([Ex,Ey].^2,1);
magnetic_energy(1) = 0.5*dx*sum(Bz.^2);
gauss_error(1) = sqrt(dx)*norm(real(ifft(ik.*fft(Ex)))-charge);
gauss_error_before(1) = gauss_error(1);
net_charge(1) = dx*sum(charge);

fprintf('NuFI-HAM-BGK: %s, Nx=%d, dt=%.6g, Tend=%.6g, species=%d\n', ...
    test_case,Nx,dt,times(end),ns)
fprintf('Electromagnetic dt/dx = %.6g, dt*max(|k|) = %.6g\n',dt/dx,dt*max(abs(ik)))
if plot_results
    fig = figure('Name','NuFI-HAM-BGK');
    draw_diagnostics(fig,x,times,field_history,species,electric_energy, ...
        magnetic_energy,kinetic_energy,mass,gauss_error,1);
end

for n = 1:nsteps
    timer = tic;
    restart_now = nt_restart>0 && isfinite(nt_restart) && mod(n,nt_restart)==0;
    % Physical old time = times(n), new time = times(n+1).
    % First electric half-step: Faraday update, using OLD Ey.
    Ex_hat = fft(field_history(:,1,n));
    Ey_hat = fft(field_history(:,2,n)); Bz_hat = fft(field_history(:,3,n));
    Bstar_hat = Bz_hat-0.5*dt*ik.*Ey_hat;
    Bstar = real(ifft(Bstar_hat)); Bstar_history(:,n) = Bstar;
    stage_pp(n) = interpolate_columns(x,Bstar,Lx,interp_method);

    % H_f integrated current, after the first electric and magnetic half
    % steps. The input is reconstructed from the old COLLISIONAL history.
    % g(x,u,v) = f_old(x,Q(x)*(u,v)-dt/2*(q/m)*E_old(x)),
    % Q = inverse magnetic rotation through the stage Bstar.
    Jx_hat = zeros(Nx,1); Jy_hat = zeros(Nx,1);
    for s = 1:ns
        sp = species{s};
        [U0,V0] = undo_rotation(sp.U,sp.V,Bstar,-0.5*dt*sp.q/sp.m);
        U0 = U0-0.5*dt*sp.q/sp.m*field_history(:,1,n);
        V0 = V0-0.5*dt*sp.q/sp.m*field_history(:,2,n);
        g = reconstruct(n,sp.X,U0,V0,sp,field_pp,arrival_field_pp,stage_pp,dt,Lx);
        % FFT in x only. J_hat = q*integral v*K(k,vx)*g_hat dv.
        integrated_g_hat = fft(g,[],1).*sp.kernel;
        Jx_hat = Jx_hat+sp.current_weights*(integrated_g_hat*sp.u');
        Jy_hat = Jy_hat+sp.current_weights*(integrated_g_hat*sp.v');
    end

    % First magnetic half-step, H_f, second magnetic half-step, and final
    % electric half-step. No filter or mean-field removal. The optional
    % Gauss projection is applied only after recovering the new moments.
    Ex_hat = Ex_hat-Jx_hat;
    Ey_hat = Ey_hat-dt*ik.*Bstar_hat-Jy_hat;
    Ex = real(ifft(Ex_hat)); Ey = real(ifft(Ey_hat));
    Bz = real(ifft(Bstar_hat-0.5*dt*ik.*fft(Ey)));
    field_history(:,:,n+1) = [Ex,Ey,Bz];
    field_pp(n+1,:) = interpolate_columns(x,[Ex,Ey,Bz],Lx,interp_method);
    arrival_field_pp(n+1,:) = field_pp(n+1,:);
    Ex_before_cleaning(:,n+1) = Ex;

    % Now all characteristic footpoints are known. Solve local BGK moment
    % equations, independently for each species and spatial grid point.
    charge = rho_background+zeros(Nx,1);
    for s = 1:ns
        sp = species{s};
        [X0,U0,V0] = backward_map(sp.X,sp.U,sp.V,field_pp(n,:), ...
            arrival_field_pp(n+1,:),stage_pp{n},dt,sp.q/sp.m,Lx);
        F_adv = reconstruct(n,X0,U0,V0,sp,field_pp,arrival_field_pp,stage_pp,dt,Lx);
        U = F_adv*sp.weights;
        if ~sp.collisionless
            % M_old and nu_old are evaluated at the OLD characteristic
            % position and velocity. R and S are the known moment vectors
            % in equation (44) of the VM-BGK notes.
            [M_old,nu_old] = equilibrium_at(X0,U0,V0,sp.moment_pp(n,:),sp.nu,Lx);
            S = M_old*sp.weights;
            R = (exp(-0.5*dt*nu_old).*(F_adv-M_old))*sp.weights;
            for it = 1:max_iter
                P = primitive_moments(U);
                nu_new = sp.nu(P(:,1),P(:,4));
                M_new = maxwellian(sp.U,sp.V,P(:,1),P(:,2),P(:,3),P(:,4));
                [~,~,c1] = time_weights(0.5*dt*(nu_old+nu_new));
                U_next = S+exp(-0.5*dt*nu_new).*R+(c1.*(M_new-M_old))*sp.weights;
                residual = relative_residual(U_next,U);
                % Retain the trial U corresponding to this evaluated residual.
                if residual<=tol || it==max_iter, break; end
                U = U+relaxation_factor*(U_next-U);
            end
            iterations(n,s) = it; nonlinear_residual(n,s) = residual;
            % Diagnostic: moments of the actual reconstructed new f versus U.
            [qexp,c0,c1] = time_weights(0.5*dt*(nu_old+nu_new));
            F_now = qexp.*F_adv+c0.*M_old+c1.*M_new;
            moment_defect(n,s) = relative_residual(F_now*sp.weights,U);
        else
            P = primitive_moments(U);
            F_now = F_adv;
        end
        % F_now is the updated collisional distribution on the restart grid.
        % Reuse it directly, without another reconstruction or moment solve.
        if restart_now
            sp.restart_values = F_now;
            sp.restart_index = n+1;
        end
        sp.history(:,:,n+1) = P;
        sp.moment_pp(n+1,:) = interpolate_columns(x,P,Lx,interp_method);
        species{s} = sp;
        charge = charge+sp.q*P(:,1);
        mass(n+1,s) = dx*sum(P(:,1));
        kinetic_energy(n+1,s) = sp.m*dx*sum(U(:,4));
        max_dt_nu(n+1,s) = dt*max(sp.nu(P(:,1),P(:,4)));
    end
    % Gauss's law: d_x Ex = charge, with charge from the NEW collisional
    % moments. Project only Ex, preserving its mean and the Nyquist null
    % mode (if present). Neither net charge nor the Nyquist charge defect
    % can be corrected by this derivative operator.
    gauss_error_before(n+1) = sqrt(dx)*norm(real(ifft(ik.*fft(Ex)))-charge);
    if gauss_clean
        Ex_hat = fft(Ex); charge_hat = fft(charge);
        Ex_hat(ik~=0) = charge_hat(ik~=0)./ik(ik~=0);
        Ex = real(ifft(Ex_hat));
        gauss_correction(n+1) = sqrt(dx)*norm(Ex-Ex_before_cleaning(:,n+1));
        % The projection changes the physical field, not the distribution.
        % Keep the original arrival field for the completed map; the
        % cleaned field is used to start the next time step.
        field_history(:,1,n+1) = Ex;
        field_pp(n+1,1) = interpolate_columns(x,Ex,Lx,interp_method);
    end
    electric_energy(n+1,:) = 0.5*dx*sum([Ex,Ey].^2,1);
    magnetic_energy(n+1) = 0.5*dx*sum(Bz.^2);
    gauss_error(n+1) = sqrt(dx)*norm(real(ifft(ik.*fft(Ex)))-charge);
    net_charge(n+1) = dx*sum(charge);
    if verbose
        fprintf('t=%8.4f  iter=%4d  residual=%.3e  Gauss=%.3e  max(dt*nu)=%.3g  time=%.2fs\n', ...
            times(n+1),max(iterations(n,:)),max(nonlinear_residual(n,:)), ...
            gauss_error(n+1),max(max_dt_nu(n+1,:)),toc(timer))
        if gauss_clean
            fprintf('  Gauss before cleaning=%.3e  Ex correction=%.3e\\n', ...
                gauss_error_before(n+1),gauss_correction(n+1));
        end
        if restart_now
            fprintf('  Cubic restart at step %d, t=%.6g\n',n,times(n+1));
        end
    end
    if plot_results && (mod(n,nt_plot)==0 || n==nsteps)
        draw_diagnostics(fig,x,times,field_history,species,electric_energy, ...
            magnetic_energy,kinetic_energy,mass,gauss_error,n+1);
    end
end

% Arbitrary-point reconstruction at physical time step n = 0,...,nsteps.
% eval_f retains full-history reconstruction from the original f0. This
% deliberately omits restart interpolation when postprocessing the history.
% eval_f_restarted uses the latest checkpoint for times at or after it;
% earlier times fall back to full-history reconstruction. Older checkpoints
% are not retained, so this is not an exact replay of earlier restarted states.
eval_f_species = cell(1,ns); eval_f_restarted_species = cell(1,ns);
history = cell(1,ns); restart_values = cell(1,ns); restart_steps = zeros(1,ns);
for s = 1:ns
    sp = species{s}; history{s} = sp.history;
    restart_values{s} = sp.restart_values; restart_steps(s) = sp.restart_index-1;
    eval_f_restarted_species{s} = @(X,U,V,n) reconstruct(n+1,X,U,V,sp,field_pp,arrival_field_pp,stage_pp,dt,Lx);
    sp.restart_index = 1; sp.restart_values = [];
    eval_f_species{s} = @(X,U,V,n) reconstruct(n+1,X,U,V,sp,field_pp,arrival_field_pp,stage_pp,dt,Lx);
end
eval_f = eval_f_species{1};
eval_f_restarted = eval_f_restarted_species{1};
total_energy = sum(electric_energy,2)+magnetic_energy+sum(kinetic_energy,2);
result = struct('x',x,'times',times,'dt',dt, ...
    'field_history',field_history,'Bstar_history',Bstar_history, ...
    'history',{history},'species_parameters',species_parameters, ...
    'rho_background',rho_background,'mass',mass,'kinetic_energy',kinetic_energy, ...
    'electric_energy',electric_energy,'magnetic_energy',magnetic_energy, ...
    'total_energy',total_energy,'gauss_error',gauss_error,'net_charge',net_charge, ...
    'gauss_error_before',gauss_error_before,'gauss_correction',gauss_correction, ...
    'Ex_before_cleaning',Ex_before_cleaning, ...
    'iterations',iterations,'nonlinear_residual',nonlinear_residual, ...
    'moment_defect',moment_defect,'max_dt_nu',max_dt_nu, ...
    'restart_steps',restart_steps,'restart_values',{restart_values});
% Save parameter metadata for compatibility with the earlier MAT-file format.
% These fields are output only; the solver uses the plain variables above.
result.settings = struct('test_case',test_case,'Nx',Nx,'Nu',Nu,'Nv',Nv, ...
    'dt',requested_dt,'Tend',Tend,'interp_method',interp_method, ...
    'collision_model',collision_model,'mu_ref',mu_ref,'omega',omega, ...
    'nu_constant',nu_constant,'tol',tol,'max_iter',max_iter, ...
    'relaxation_factor',relaxation_factor,'nt_restart',nt_restart,'gauss_clean',gauss_clean, ...
    'plot_results',plot_results, ...
    'nt_plot',nt_plot,'verbose',verbose,'save_solution',save_solution, ...
    'output_dir',output_dir,'q',q,'m',m,'Ex_mean0',Ex_mean0, ...
    'rho_background',rho_background,'Lx',Lx,'umin',umin,'umax',umax, ...
    'vmin',vmin,'vmax',vmax,'f0',f0,'Ey0',Ey0,'Bz0',Bz0);
if exist('bgk_settings','var') && isfield(bgk_settings,'species')
    result.settings.species = species_parameters;
end
if save_solution
    if ~exist(output_dir,'dir'), mkdir(output_dir); end
    save(fullfile(output_dir,'nufi_ham_bgk_1x2v.mat'),'result','-v7.3');
end

%% Local functions

function f = normal_1d(v,u,T)
    f = exp(-0.5*(v-u).^2./T)./sqrt(2*pi*T);
end

function M = maxwellian(U,V,rho,ux,uy,T)
    M = rho./(2*pi*T).*exp(-0.5*((U-ux).^2+(V-uy).^2)./T);
end

function P = primitive_moments(U)
    % U = (rho,jx,jy,Ekin), P = (rho,ux,uy,T), dv = 2.
    rho = U(:,1); ux = U(:,2)./rho; uy = U(:,3)./rho;
    T = 0.5*(2*U(:,4)./rho-ux.^2-uy.^2);
    P = [rho,ux,uy,T];
end

function pp = interpolate_columns(x,A,Lx,method)
    % MATLAB interpolation on periodic copies of the nodal data. Evaluate
    % only in the middle period; the interpolation coefficients are cached.
    xe = [x-Lx;x;x+Lx;x(1)+2*Lx];
    pp = cell(1,size(A,2));
    for j = 1:size(A,2)
        a = A(:,j);
        pp{j} = interp1(xe,[a;a;a;a(1)],method,'pp');
    end
end

function [U,V] = undo_rotation(U,V,B,angle_factor)
    % Lorentz rotation: dU/dt=(q/m)*V*B, dV/dt=-(q/m)*U*B.
    % theta = -dt/2*(q/m)*B for a backward magnetic half-step.
    theta = angle_factor*B;
    c = cos(theta); s = sin(theta);
    Uold = U;
    U = c.*Uold+s.*V;
    V = -s.*Uold+c.*V;
end

function [X,U,V] = backward_map(X,U,V,Eold,Enew,Bstar,dt,qm,Lx)
    % Inverse of H_E/2, H_B/2, H_f, H_B/2, H_E/2.
    % Undo the LAST electric half-step with Enew, then the common Bstar.
    X = mod(X,Lx);
    U = U-0.5*dt*qm*ppval(Enew{1},X);
    V = V-0.5*dt*qm*ppval(Enew{2},X);
    [U,V] = undo_rotation(U,V,ppval(Bstar,X),-0.5*dt*qm);
    X = mod(X-dt*U,Lx);
    % Undo the FIRST magnetic half-step with the SAME stage field,
    % then the FIRST electric half-step with Eold at the OLD position.
    [U,V] = undo_rotation(U,V,ppval(Bstar,X),-0.5*dt*qm);
    U = U-0.5*dt*qm*ppval(Eold{1},X);
    V = V-0.5*dt*qm*ppval(Eold{2},X);
end

function [M,nu_value] = equilibrium_at(X,U,V,Ppp,nu,Lx)
    X = mod(X,Lx);
    rho = ppval(Ppp{1},X); ux = ppval(Ppp{2},X);
    uy = ppval(Ppp{3},X); T = ppval(Ppp{4},X);
    M = maxwellian(U,V,rho,ux,uy,T);
    nu_value = nu(rho,T);
end

function [qexp,c0,c1] = time_weights(dt_nu)
    % dt_nu = dt/2*(nu_old+nu_new). qexp = exp(-dt_nu),
    % c1 = 1-(1-exp(-dt_nu))/dt_nu, c0 = 1-qexp-c1.
    qexp = exp(-dt_nu); c1 = zeros(size(dt_nu));
    small = abs(dt_nu)<1e-4;
    z = dt_nu(small);
    c1(small) = z.*(0.5+z.*(-1/6+z.*(1/24+z.*(-1/120+z/720))));
    z = dt_nu(~small);
    c1(~small) = 1+expm1(-z)./z;
    c0 = -expm1(-dt_nu)-c1;
end

function f = reconstruct(n,X,U,V,sp,field_pp,arrival_field_pp,stage_pp,dt,Lx)
    % n is the MATLAB history index (physical time (n-1)*dt).
    % At the beginning of iteration j, exp_factor is the product of the
    % exponential weights qexp for all already traversed later intervals.
    % Accumulate the two Maxwellian source terms backwards, and finally
    % add the distribution at the latest restart (or the original f0)
    % multiplied by the full exp_factor.
    first = sp.restart_index;
    if n<first, first = 1; end % Older checkpoint not retained.
    f = zeros(size(X)); exp_factor = ones(size(X));
    X = mod(X,Lx);
    if ~sp.collisionless && n>first
        [M_new,nu_new] = equilibrium_at(X,U,V,sp.moment_pp(n,:),sp.nu,Lx);
    end
    for j = n:-1:first+1
        [X,U,V] = backward_map(X,U,V,field_pp(j-1,:),arrival_field_pp(j,:), ...
            stage_pp{j-1},dt,sp.q/sp.m,Lx);
        if ~sp.collisionless
            [M_old,nu_old] = equilibrium_at(X,U,V,sp.moment_pp(j-1,:),sp.nu,Lx);
            [qexp,c0,c1] = time_weights(0.5*dt*(nu_old+nu_new));
            f = f+exp_factor.*(c0.*M_old+c1.*M_new);
            exp_factor = exp_factor.*qexp;
            M_new = M_old; nu_new = nu_old;
        end
    end
    if first==1
        f = f+exp_factor.*sp.f0(X,U,V);
    else
        f = f+exp_factor.*cubic_restart(X,U,V,sp,Lx);
    end
end

function f = cubic_restart(X,U,V,sp,Lx)
    % Tensor-product Catmull-Rom interpolation as in cubic_interpolation_3d
    % in nufi_ham_1x2v.cpp. x is periodic, velocity stencils are clamped.
    % Outside the velocity box f=0. Between the outermost midpoint node
    % and the box boundary use constant extension to that node.
    f = zeros(size(X));
    inside = U>=sp.umin & U<=sp.umax & V>=sp.vmin & V<=sp.vmax;
    Nx = size(sp.restart_values,1);
    gx = mod(X(inside),Lx)/(Lx/Nx);
    gu = min(sp.Nu-1,max(0,(U(inside)-sp.umin)/sp.du-0.5));
    gv = min(sp.Nv-1,max(0,(V(inside)-sp.vmin)/sp.dv-0.5));
    [ix,wx] = cubic_stencil(gx,Nx,true);
    [iu,wu] = cubic_stencil(gu,sp.Nu,false);
    [iv,wv] = cubic_stencil(gv,sp.Nv,false);
    values = sp.restart_values(:);
    % Linear index in the Nx by Nu by Nv tensor is
    % ix + Nx*((iu-1)+Nu*(iv-1)), using one-based indices.
    result = zeros(numel(gx),1);
    for c = 1:4
        val_v = zeros(size(result));
        for b = 1:4
            val_u = zeros(size(result));
            for a = 1:4
                index = ix(:,a)+Nx*((iu(:,b)-1)+sp.Nu*(iv(:,c)-1));
                val_u = val_u+wx(:,a).*values(index);
            end
            val_v = val_v+wu(:,b).*val_u;
        end
        result = result+wv(:,c).*val_v;
    end
    f(inside) = result;
end

function [indices,weights] = cubic_stencil(g,N,periodic)
    % g is the zero-based continuous grid coordinate, t its fractional
    % part. Catmull-Rom weights multiply samples at floor(g)+[-1,0,1,2].
    base = floor(g(:)); t = g(:)-base;
    indices = base+(-1:2);
    if periodic
        indices = mod(indices,N)+1;
    else
        indices = min(N-1,max(0,indices))+1;
    end
    t2 = t.^2; t3 = t.^3;
    weights = 0.5*[-t+2*t2-t3, 2-5*t2+3*t3, t+4*t2-3*t3, -t2+t3];
end

function r = relative_residual(A,B)
    r = max(abs(A(:)-B(:))./max(1,max(abs(A(:)),abs(B(:)))));
end

function draw_diagnostics(fig,x,times,fields,species,EE,BE,KE,mass,gle,n)
    figure(fig); clf;
    subplot(2,3,1); plot(x,fields(:,:,n),'LineWidth',1.3);
    xlabel('x'); title(sprintf('Fields, t = %.4g',times(n))); grid on;
    legend('E_x','E_y','B_z','Location','best');
    subplot(2,3,2); hold on;
    for s=1:numel(species)
        plot(x,species{s}.history(:,1,n),'LineWidth',1.3);
    end
    xlabel('x'); title('Density'); grid on;
    subplot(2,3,3); hold on;
    for s=1:numel(species)
        plot(x,species{s}.history(:,4,n),'LineWidth',1.3);
    end
    xlabel('x'); title('Temperature'); grid on;
    subplot(2,3,4);
    semilogy(times(1:n),[EE(1:n,:),BE(1:n)],'LineWidth',1.3);
    xlabel('t'); title('Field energies'); grid on;
    legend('E_x energy','E_y energy','B_z energy','Location','best');
    subplot(2,3,5);
    energy = sum(EE(1:n,:),2)+BE(1:n)+sum(KE(1:n,:),2);
    plot(times(1:n),[mass(1:n,:)./mass(1,:)-1,energy/energy(1)-1],'LineWidth',1.3);
    xlabel('t'); title('Conservation errors'); grid on;
    labels = arrayfun(@(s) sprintf('Mass %d',s),1:numel(species),'UniformOutput',false);
    if numel(species)==1, labels = {'Mass'}; end
    legend([labels,{'Total energy'}],'Location','best');
    subplot(2,3,6); semilogy(times(1:n),gle(1:n),'LineWidth',1.3);
    xlabel('t'); title('Gauss law defect (L^2)'); grid on;
    drawnow;
end
