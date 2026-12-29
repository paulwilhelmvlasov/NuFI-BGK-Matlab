% Copyright (C) 2026 Rostislav-Paul Wilhelm
% SPDX-License-Identifier: GPL-3.0-or-later
%
% Part of NuFI-BGK. See LICENSE for licensing details.
% Please cite the corresponding publication or software repository.

% nufi_bgk_1x3v_full_trapezoidal_frequency.m
% Force-free 1x3v BGK Couette flow with diffuse moving walls.
% Full tensor-product midpoint quadrature in (vx,vy,vz).
% NuFI: only the moment and wall-density histories are retained in time.
% Full velocity arrays are used for the current time step only.
% Uses continuous Maxwellians, not moment-matched discrete Maxwellians.
% On each characteristic interval [t_s,t_k] of length h=t_k-t_s,
% approximate the collision frequency integral by h*(nu_start+nu_end)/2.
% The Maxwellian is interpolated linearly between the two endpoints.
% At a wall intersection, t_s is the hit time, not the previous time node.

%clear
%close all
%clc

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

Nx = 101;                     % spatial nodes, including both walls
Nv = 16;                      % quadrature nodes per velocity direction
vmax = 6.0;
dt = 0.1;
Tend = 8.0;

tol = 1e-12;
max_iter = 100;
batch_size = 256;

make_plot = true;
plot_stride = 1;
verbose = true;

interp_method = 'spline';     % MATLAB interp1 method, e.g. 'linear' or 'spline'
save_solution = false;
output_dir = pwd;

% Optional settings supplied by an external script or test driver.
% Only fields present in bgk_settings override the standalone defaults.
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
    if isfield(bgk_settings,'tol'), tol = bgk_settings.tol; end
    if isfield(bgk_settings,'max_iter'), max_iter = bgk_settings.max_iter; end
    if isfield(bgk_settings,'batch_size'), batch_size = bgk_settings.batch_size; end
    if isfield(bgk_settings,'interp_method'), interp_method = bgk_settings.interp_method; end
    if isfield(bgk_settings,'make_plot'), make_plot = bgk_settings.make_plot; end
    if isfield(bgk_settings,'plot_stride'), plot_stride = bgk_settings.plot_stride; end
    if isfield(bgk_settings,'verbose'), verbose = bgk_settings.verbose; end
    if isfield(bgk_settings,'save_solution'), save_solution = bgk_settings.save_solution; end
    if isfield(bgk_settings,'output_dir'), output_dir = bgk_settings.output_dir; end
    % Same names as in the 1x1v comparison scripts (take precedence).
    if isfield(bgk_settings,'collision_model'), mode = bgk_settings.collision_model; end
    if isfield(bgk_settings,'plot_results'), make_plot = bgk_settings.plot_results; end
    if isfield(bgk_settings,'nt_plot'), plot_stride = bgk_settings.nt_plot; end
end

% ========================================================================
% grids and time step
% ========================================================================

assert(Nx>=2 && Nv>=2 && dt>0 && Tend>0 && L>0);
assert(all(uw(:,1)==0),'Wall velocity must be tangential.');
assert(strcmp(mode,'vhs') || strcmp(mode,'constant'));
assert(rho0>0 && T0>0 && all(Tw>0) && mu_ref>0 && nu_constant>=0);
assert(batch_size>=1 && batch_size==floor(batch_size));

x=linspace(0,L,Nx).'; dx=x(2)-x(1);
dv=2*vmax/Nv; v=-vmax+((1:Nv)-0.5)*dv;
w=dv*ones(Nv,1);
[VX,VY,VZ]=ndgrid(v,v,v);
vel=[VX(:),VY(:),VZ(:)]; Nvel=size(vel,1);
vx=vel(:,1); vy=vel(:,2);
psi=dv^3*[ones(Nvel,1),vel,0.5*sum(vel.^2,2)];
psi_xy=dv^3*vx.*vy;
positive=vx>0; negative=vx<0;
flux_weight=dv^3*vx;
nsteps=ceil(Tend/dt); dt=Tend/nsteps;
times=(0:nsteps)*dt;
P0=[rho0,u0,T0];
wallP=[1,uw(1,:),Tw(1);1,uw(2,:),Tw(2)];
wallF=[maxwellian(wallP(1,:),vel).';maxwellian(wallP(2,:),vel).'];
left_den=wallF(1,positive)*flux_weight(positive);
right_den=-wallF(2,negative)*flux_weight(negative);

% ========================================================================
% initial condition and histories
% ========================================================================

% Initial condition: impose the diffuse inflow law at the t=0 corners.
F=repmat(maxwellian(P0,vel).',Nx,1);
sigma=wall_density(F,positive,negative,flux_weight,left_den,right_den);
F(1,positive)=sigma(1)*wallF(1,positive);
F(end,negative)=sigma(2)*wallF(2,negative);
[P,shear]=moments(F,psi,psi_xy);
P_hist=zeros(Nx,5,nsteps+1); P_hist(:,:,1)=P;
sigma_hist=zeros(2,nsteps+1); sigma_hist(:,1)=sigma;
mass_hist=zeros(1,nsteps+1); mass_hist(1)=trapz(x,P(:,1));
shear_hist=zeros(Nx,nsteps+1); shear_hist(:,1)=shear;
flux_hist=zeros(2,nsteps+1); flux_hist(:,1)=F([1,end],:)*flux_weight;
change_hist=zeros(1,nsteps); iterations=zeros(1,nsteps);
residual_hist=zeros(1,nsteps);

% Batch velocity nodes to bound temporary reconstruction memory.
% The full distribution is evaluated at every tensor-product node.
starts=1:batch_size:Nvel;
Fstart=zeros(Nx,Nvel); Mold=zeros(Nx,Nvel); nu_old=zeros(Nx,Nvel);
if verbose
    fprintf('Full 1x3v (trapezoidal frequency): Nx=%d, Nv=%d^3, dt=%g, Courant number=%g, steps=%d\n',Nx,Nv,dt,vmax*dt/dx,nsteps);
end
if make_plot, fig=figure; draw_profiles(fig,x,P,shear,0); end

% ========================================================================
% time stepping
% ========================================================================

for n=1:nsteps
    Pold=P_hist(:,:,n); sold=sigma_hist(:,n);
    % The departure values are reconstructed from the known history once.
    for first=starts
        cols=first:min(first+batch_size-1,Nvel);
        [X,V,I]=phase_grid(x,vel(cols,:));
        [~,Xs,side,~]=geometry(X,V(:,1),dt,L);
        stay=side==0;
        fs=zeros(size(X));
        fs(stay)=reconstruct(Xs(stay),V(stay,:),n-1,dt,x,P_hist,sigma_hist,P0,wallP,L,mode,mu_ref,omega,nu_constant,interp_method);
        Fstart(:,cols)=reshape(fs,Nx,[]);
        Pstart=interpolate(x,Pold,Xs,interp_method);
        Mold(:,cols)=reshape(maxwellian(Pstart,V),Nx,[]);
        nu_old(:,cols)=reshape(frequency(Pstart,mode,mu_ref,omega,nu_constant),Nx,[]);
    end
    Pnew=Pold; snew=sold;
    for it=1:max_iter
        for first=starts
            cols=first:min(first+batch_size-1,Nvel);
            [X,V,I]=phase_grid(x,vel(cols,:));
            [h,Xs,side,a]=geometry(X,V(:,1),dt,L);
            hit=side>0;
            Pend=Pnew(I,:);
            nu_end=frequency(Pend,mode,mu_ref,omega,nu_constant);
            nu_start=reshape(nu_old(:,cols),[],1);
            fs=reshape(Fstart(:,cols),[],1);
            ms=reshape(Mold(:,cols),[],1);
            if any(hit)
                % Interpolate the wall density and the gas moments to the hit time.
                Ps=(1-a(hit)).*interpolate(x,Pold,Xs(hit),interp_method) ...
                    +a(hit).*Pend_wall(Pnew,side(hit));
                ms(hit)=maxwellian(Ps,V(hit,:));
                % Use the gas moments at the hit time for the starting frequency.
                nu_start(hit)=frequency(Ps,mode,mu_ref,omega,nu_constant);
                sh=(1-a(hit)).*sold(side(hit))+a(hit).*snew(side(hit));
                fs(hit)=sh.*maxwellian(wallP(side(hit),:),V(hit,:));
            end
            % z approximates the collision frequency integral over the interval of length h.
            z=0.5*h.*(nu_start+nu_end);
            [q,c0,c1]=time_weights(z);
            F(:,cols)=reshape(q.*fs+c0.*ms+c1.*maxwellian(Pend,V),Nx,[]);
        end
        snext=wall_density(F,positive,negative,flux_weight,left_den,right_den);
        [Pnext,shear]=moments(F,psi,psi_xy);
        err=max([max(abs(Pnext(:)-Pnew(:))),max(abs(snext-snew))]);
        Pnew=Pnext; snew=snext;
        if err<tol, break; end
    end
    % Record the final fixed-point update norm, even if max_iter is reached.
    residual_hist(n)=err;
    P=Pnew; sigma=snew;
    P_hist(:,:,n+1)=P; sigma_hist(:,n+1)=sigma;
    mass_hist(n+1)=trapz(x,P(:,1)); shear_hist(:,n+1)=shear;
    flux_hist(:,n+1)=F([1,end],:)*flux_weight;
    iterations(n)=it; change_hist(n)=max(abs(P(:)-Pold(:)))/dt;
    if mod(n,plot_stride)==0 || n==nsteps
        if verbose
            fprintf('t=%7.3f  change/dt=%9.2e  mass=%9.6f  wall flux=%9.2e  residual=%9.2e  it=%d\n', ...
                times(n+1),change_hist(n),mass_hist(n+1),max(abs(flux_hist(:,n+1))),residual_hist(n),it);
        end
        if make_plot, draw_profiles(fig,x,P,shear,times(n+1)); end
    end
end

% Final macroscopic profiles are available directly in the workspace.
rho = P(:,1);
u = P(:,2:4);
T = P(:,5);
wall_flux_hist = flux_hist;

% Optional reconstruction at arbitrary phase-space points after the run:
% f = eval_f(X,VX,VY,VZ,nsteps);
eval_f = @(X,VX,VY,VZ,n) eval_full(X,VX,VY,VZ,n,dt,x,P_hist, ...
    sigma_hist,P0,wallP,L,mode,mu_ref,omega,nu_constant,interp_method,batch_size);


% Optional export for parameter studies (no additional reconstruction).
if save_solution
    if ~exist(output_dir,'dir'), mkdir(output_dir); end
    method_file = 'nufi_bgk_1x3v_full_trapezoidal_frequency';
    test_case = 'couette';
    collision_model = mode;
    rho_hist = reshape(P_hist(:,1,:),Nx,nsteps+1);
    u_hist = P_hist(:,2:4,:);
    T_hist = reshape(P_hist(:,5,:),Nx,nsteps+1);
    p_hist = rho_hist.*T_hist;
    nonlinear_residual = residual_hist;
    output_file = fullfile(output_dir,[method_file '_couette.mat']);
    save(output_file,'method_file','test_case','x','v','times','dt','Tend','Nx','Nv','vmax', ...
         'L','rho0','u0','T0','Tw','uw','P0','wallP','mode','collision_model','mu_ref','omega','nu_constant', ...
         'interp_method','tol','max_iter','P_hist','sigma_hist','rho_hist','u_hist','T_hist','p_hist', ...
         'rho','u','T','mass_hist','shear_hist','flux_hist','change_hist','iterations','residual_hist','nonlinear_residual','batch_size');
    if verbose, fprintf('Saved data to %s\n',output_file); end
end

% ========================================================================
% local functions
% ========================================================================

function [X,V,I]=phase_grid(x,vel)
Nx=numel(x); Nv=size(vel,1);
X=repmat(x,Nv,1); V=repelem(vel,Nx,1); I=repmat((1:Nx).',Nv,1);
end

function F=reconstruct(X,V,n,dt,x,Ph,Sh,P0,wallP,L,mode,mu_ref,omega,nu_constant,interp_method)
% Backward characteristic reconstruction at individual 3D velocity points.
% exp_factor is the product of q over intervals already traversed backwards.
X=X(:); N=numel(X); F=zeros(N,1); exp_factor=ones(N,1); ids=(1:N).';
for k=n:-1:1
    if isempty(ids), break; end
    [h,Xs,side,a]=geometry(X(ids),V(ids,1),dt,L);
    Pk=interpolate(x,Ph(:,:,k+1),X(ids),interp_method);
    Ps=interpolate(x,Ph(:,:,k),Xs,interp_method);
    hit=side>0;
    if any(hit)
        Ps(hit,:)=(1-a(hit)).*Ps(hit,:)+a(hit).*Pend_wall(Ph(:,:,k+1),side(hit));
    end
    % Ps describes the starting gas moments, including at a wall hit.
    nu_start=frequency(Ps,mode,mu_ref,omega,nu_constant);
    nu_end=frequency(Pk,mode,mu_ref,omega,nu_constant);
    [q,c0,c1]=time_weights(0.5*h.*(nu_start+nu_end));
    F(ids)=F(ids)+exp_factor(ids).*(c0.*maxwellian(Ps,V(ids,:))+c1.*maxwellian(Pk,V(ids,:)));
    exp_factor(ids)=exp_factor(ids).*q;
    if any(hit)
        j=ids(hit); s=side(hit);
        sh=(1-a(hit)).*Sh(s,k)+a(hit).*Sh(s,k+1);
        F(j)=F(j)+exp_factor(j).*sh.*maxwellian(wallP(s,:),V(j,:));
    end
    ids=ids(~hit); X(ids)=Xs(~hit);
end
if ~isempty(ids)
    s=zeros(numel(ids),1);
    s(X(ids)<=0 & V(ids,1)>0)=1; s(X(ids)>=L & V(ids,1)<0)=2;
    P=repmat(P0,numel(ids),1); hit=s>0;
    P(hit,:)=wallP(s(hit),:); P(hit,1)=Sh(s(hit),1);
    F(ids)=F(ids)+exp_factor(ids).*maxwellian(P,V(ids,:));
end
end

function F=eval_full(X,VX,VY,VZ,n,dt,x,Ph,Sh,P0,wallP,L,mode,mu_ref,omega,nu_constant,interp_method,batch_size)
assert(isscalar(n) && n==floor(n) && n>=0 && n<size(Ph,3),'Invalid time index.');
sz=size(X+VX+VY+VZ); Z=zeros(sz);
X=X+Z; VX=VX+Z; VY=VY+Z; VZ=VZ+Z;
assert(all(X(:)>=0 & X(:)<=L),'Position outside channel.');
F=zeros(numel(X),1); V=[VX(:),VY(:),VZ(:)];
Nx=numel(x);
for first=1:Nx*batch_size:numel(X)
    ids=first:min(first+Nx*batch_size-1,numel(X));
    F(ids)=reconstruct(X(ids),V(ids,:),n,dt,x,Ph,Sh,P0,wallP,L,mode,mu_ref,omega,nu_constant,interp_method);
end
F=reshape(F,sz);
end

function [h,Xs,side,a]=geometry(X,V,dt,L)
Xs=X-V*dt; h=dt*ones(size(X)); side=zeros(size(X));
left=V>0 & Xs<=0; right=V<0 & Xs>=L;
side(left)=1; side(right)=2;
h(left)=X(left)./V(left); h(right)=(X(right)-L)./V(right);
Xs(left)=0; Xs(right)=L;
h=max(0,min(dt,h)); a=1-h/dt;
end

function P = interpolate(x,data,X,interp_method)
% Interpolate all five primitive moments on the spatial grid.
% Clamp query positions to the channel as in the original implementation.
P = interp1(x,data,max(x(1),min(x(end),X(:))),interp_method);
end

function P=Pend_wall(data,side)
P=data(1+(side-1)*(size(data,1)-1),:);
end

function F=maxwellian(P,V)
T=P(:,5);
F=P(:,1)./(2*pi*T).^(3/2).*exp(-0.5*sum((V-P(:,2:4)).^2,2)./T);
end

function [P,shear]=moments(F,psi,psi_xy)
U=F*psi; rho=U(:,1); u=U(:,2:4)./rho;
T=(2*U(:,5)./rho-sum(u.^2,2))/3;
P=[rho,u,T]; shear=F*psi_xy-rho.*u(:,1).*u(:,2);
end

function sigma=wall_density(F,pos,neg,fw,left_den,right_den)
sigma=[-F(1,neg)*fw(neg)/left_den; F(end,pos)*fw(pos)/right_den];
end

function nu=frequency(P,mode,mu_ref,omega,nu_constant)
if strcmp(mode,'vhs'), nu=P(:,1).*P(:,5).^(1-omega)/mu_ref;
else, nu=nu_constant+zeros(size(P,1),1); end
end

function [q,c0,c1]=time_weights(z)
% z = h*(nu_start+nu_end)/2.
% q=exp(-z), c1=1-(1-exp(-z))/z, c0=1-q-c1 (continuous limits at z=0).
% s denotes the entries of z near zero, evaluated using a Taylor series.
q=exp(-z); c1=zeros(size(z)); small=abs(z)<1e-4; s=z(small);
c1(small)=s/2-s.^2/6+s.^3/24-s.^4/120+s.^5/720;
c1(~small)=1+expm1(-z(~small))./z(~small);
c0=-expm1(-z)-c1;
end

function draw_profiles(fig,x,P,shear,t)
figure(fig); clf;
subplot(2,2,1); plot(x,P(:,1),'LineWidth',1.5); ylabel('\rho'); grid on;
subplot(2,2,2); plot(x,P(:,3),'LineWidth',1.5); ylabel('u_y'); grid on;
subplot(2,2,3); plot(x,P(:,5),'LineWidth',1.5); ylabel('T'); xlabel('x'); grid on;
subplot(2,2,4); plot(x,shear,'LineWidth',1.5); ylabel('P_{xy}'); xlabel('x'); grid on;
sgtitle(sprintf('Full 1x3v NuFI-BGK Couette flow (trapezoidal frequency), t = %.3f',t)); drawnow;
end
