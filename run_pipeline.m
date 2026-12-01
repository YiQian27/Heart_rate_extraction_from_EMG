function run_pipeline()
%RUN_PIPELINE Extract EMG HR and run the sleep analyses.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'));
C = manuscript_config();
for k = 1:numel(C.ids)
    E = get_emg_hr(C.ids{k}, false);
    fprintf('%s: EMG HR coverage %.1f%%\n', E.id, 100*E.coverage);
end
lf_hf_power();
vlf_infraslow_sigma();
sigma_hr_xcorr();
fprintf('Analysis outputs saved in %s\n', C.result_dir);
end
