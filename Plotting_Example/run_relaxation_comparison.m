function run_relaxation_comparison
% Common parameters for the homogeneous relaxation study.
folder = fileparts(mfilename('fullpath'));
bgk_settings.test_case = 'homogeneous_relaxation';
bgk_settings.Nx = 32;
bgk_settings.Nv = 32;
bgk_settings.dt = 0.1;
bgk_settings.Tend = 5;
bgk_settings.vmax = 12;
bgk_settings.interp_method = 'linear';
bgk_settings.nu_constant = 1;
bgk_settings.Nv_snapshot = 401;
bgk_settings.plot_results = false;
bgk_settings.output_dir = fullfile(folder,'relaxation_results');

% Use a common time grid ending exactly at Tend for all three scripts.
bgk_settings.dt = bgk_settings.Tend/max(1,round(bgk_settings.Tend/bgk_settings.dt));
status = run_bgk_methods(bgk_settings);
save(fullfile(bgk_settings.output_dir,'run_status.mat'),'bgk_settings','status');
if all([status.success])
    plot_relaxation_comparison(bgk_settings.output_dir);
else
    fprintf(2,'At least one relaxation run failed; comparison plots not generated.\n');
end
end
