function plot_relaxation_comparison(data_dir,snapshot_times)
% Plot results from all three saved homogeneous relaxation runs.
% This function reads data only; it does not run any solver.
% Example: plot_relaxation_comparison('relaxation_results',[0.5,1,2,5])

% Paper figure settings (all dimensions in centimetres).
figure_size = [16,8];   % [width,height] for every individual plot
legend_size = [25,3];   % [width,height] for standalone legends
font_size = 16;         % Same font size for ticks, labels, titles and legends
png_resolution = 600;  % Dots per inch

if nargin<1 || isempty(data_dir)
    data_dir = fullfile(fileparts(mfilename('fullpath')),'relaxation_results');
end
if nargin<2 || isempty(snapshot_times)
    snapshot_times = [0,0.5,1,2,5];
end

[~,stems,labels] = bgk_comparison_methods;
filenames = strcat(stems,'_homogeneous_relaxation.mat');
if isfile(fullfile(data_dir,'run_status.mat'))
    info = load(fullfile(data_dir,'run_status.mat'),'status');
    if ~all([info.status.success])
        error('The latest relaxation study contains failed runs.');
    end
end
styles = {'-','--','-.'};
markers = {'o','s','^'};
colours = {'blue','red','green'};  % One colour per method, in the order above
results = cell(1,3);
for method = 1:3
    results{method} = load(fullfile(data_dir,filenames{method}));
end

reference = results{1};
% Do not silently compare simulations with different numerical parameters.
fields = {'Nx','Nv','vmax','dt','times','v_snapshots','interp_method', ...
          'nu_eq','u_beam','T_beam','rho_eq','u_eq','T_eq'};
for method = 2:3
    for k = 1:numel(fields)
        field = fields{k};
        if ~isequaln(reference.(field),results{method}.(field))
            error('Comparison requires matching parameters: %s differs.',field)
        end
    end
end

times = reference.times;
% Display exact zero errors at eps on logarithmic axes; saved data are unchanged.
error_labels = {'Relative mass error','Absolute momentum error','Relative kinetic energy error'};
error_files = {'relaxation_mass_error.png','relaxation_momentum_error.png', ...
               'relaxation_energy_error.png'};
for component = 1:3
    fig = paper_figure(error_labels{component},figure_size);
    ax = axes('Parent',fig); hold(ax,'on')
    for method = 1:3
        values = results{method}.invariant_error(:,component);
        semilogy(ax,times,max(values,eps),'LineStyle',styles{method}, ...
            'Color',colours{method},'LineWidth',1.4);
    end
    set(ax,'YScale','log');
    xlabel(ax,'t'); ylabel(ax,error_labels{component}); grid(ax,'on')
    save_png(fig,data_dir,error_files{component},font_size,png_resolution);
end

% Relaxation towards the equilibrium Maxwellian.
fig = paper_figure('Homogeneous relaxation',figure_size);
ax = axes('Parent',fig); hold(ax,'on')
for method = 1:3
    semilogy(ax,times,max(results{method}.relaxation,eps), ...
        'LineStyle',styles{method},'Color',colours{method},'LineWidth',1.4);
end
semilogy(ax,times,exp(-reference.nu_eq*times),'k:','LineWidth',1.6);
set(ax,'YScale','log');
xlabel(ax,'t'); ylabel(ax,'||f-M|| / ||f_0-M||'); grid(ax,'on')
save_png(fig,data_dir,'relaxation_rate.png',font_size,png_resolution);

% Relative distribution error against the analytical solution.
fig = paper_figure('Relative distribution error',figure_size);
ax = axes('Parent',fig); hold(ax,'on')
for method = 1:3
    semilogy(ax,times,max(results{method}.relative_error,eps), ...
        'LineStyle',styles{method},'Color',colours{method},'LineWidth',1.4);
end
set(ax,'YScale','log');
xlabel(ax,'t'); ylabel(ax,'Relative distribution error'); grid(ax,'on')
save_png(fig,data_dir,'relaxation_distribution_error.png',font_size,png_resolution);

% One figure for each selected distribution snapshot.
for snapshot = 1:numel(snapshot_times)
    % Use the nearest available simulation time and label the actual time.
    [~,index] = min(abs(times-snapshot_times(snapshot)));
    fig = paper_figure(sprintf('Distribution at t = %.4g',times(index)),figure_size);
    ax = axes('Parent',fig); hold(ax,'on')
    for method = 1:3
        data = results{method};
        plot(ax,data.v_snapshots,data.f_snapshots(index,:), ...
            'LineStyle',styles{method},'Color',colours{method}, ...
            'LineWidth',1.4,'Marker',markers{method},'MarkerSize',3, ...
            'MarkerIndices',method:24:numel(data.v_snapshots));
    end
    plot(ax,reference.v_snapshots,reference.f_exact_snapshots(index,:), ...
         'k:','LineWidth',1.6);
    xlabel(ax,'v'); ylabel(ax,'f'); title(ax,sprintf('t = %.4g',times(index))); grid(ax,'on')
    % Use the actual snapshot time in the filename (p denotes a decimal point).
    time_string = strrep(sprintf('%.12g',times(index)),'.','p');
    save_png(fig,data_dir,['relaxation_distribution_t_' time_string '.png'], ...
             font_size,png_resolution);
end

% Standalone legends: no axes or data curves are visible in these figures.
% The conservation and distribution-error plots share the three-method legend.
% Relaxation includes the exact solution; snapshots also show method markers.
save_legend('relaxation_legend_methods.png',false,false,labels,styles,markers, ...
            colours,data_dir,legend_size,font_size,png_resolution);
save_legend('relaxation_legend_rate.png',true,false,labels,styles,markers, ...
            colours,data_dir,legend_size,font_size,png_resolution);
save_legend('relaxation_legend_distributions.png',true,true,labels,styles,markers, ...
            colours,data_dir,legend_size,font_size,png_resolution);
end

function fig = paper_figure(name,figure_size)
    % Explicit physical dimensions for on-screen figures and PNG output.
    fig = figure('Name',name,'Color','w','WindowStyle','normal', ...
        'Units','centimeters','Position',[2,2,figure_size], ...
        'PaperUnits','centimeters','PaperSize',figure_size, ...
        'PaperPositionMode','manual','PaperPosition',[0,0,figure_size], ...
        'InvertHardcopy','off');
end

function save_png(fig,data_dir,filename,font_size,png_resolution)
    % Explicit colours and uniform font size, independent of MATLAB theme.
    set(fig,'Color','w');
    ax = findall(fig,'Type','axes');
    set(ax,'Color','w','XColor','k','YColor','k','ZColor','k', ...
        'GridColor',[0.5 0.5 0.5],'MinorGridColor',[0.5 0.5 0.5], ...
        'FontSize',font_size,'LabelFontSizeMultiplier',1,'TitleFontSizeMultiplier',1);
    set(findall(fig,'Type','text'),'Color','k','FontSize',font_size);
    set(findall(fig,'Type','legend'),'Color','w','TextColor','k', ...
        'EdgeColor','k','FontSize',font_size);
    drawnow
    % print uses the fixed PaperPosition instead of automatically cropping.
    print(fig,fullfile(data_dir,filename),'-dpng',sprintf('-r%d',png_resolution));
end

function save_legend(filename,include_exact,include_markers,labels,styles,markers, ...
                     colours,data_dir,legend_size,font_size,png_resolution)
    fig = paper_figure('Standalone legend',legend_size);
    ax = axes('Parent',fig,'Position',[0,0,1,1]); hold(ax,'on')
    handles = gobjects(1,3+include_exact);
    for method = 1:3
        marker = 'none';
        if include_markers
            marker = markers{method};
        end
        handles(method) = plot(ax,NaN,NaN,'LineStyle',styles{method}, ...
            'Color',colours{method},'LineWidth',1.4, ...
            'Marker',marker,'MarkerSize',3);
    end
    if include_exact
        handles(4) = plot(ax,NaN,NaN,'k:','LineWidth',1.6);
        labels = [labels,{'Exact'}];
    end
    axis(ax,'off')
    lgd = legend(ax,handles,labels,'NumColumns',3,'Orientation','horizontal', ...
        'Location','none','Box','off','Color','w','TextColor','k','FontSize',font_size);
    % Centre the legend after MATLAB has determined its dimensions.
    lgd.Units = 'normalized';
    drawnow
    pos = lgd.Position;
    lgd.Position = [(1-pos(3))/2,(1-pos(4))/2,pos(3:4)];
    save_png(fig,data_dir,filename,font_size,png_resolution);
end
