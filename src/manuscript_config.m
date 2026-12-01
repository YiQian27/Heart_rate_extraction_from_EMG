function C = manuscript_config()
%MANUSCRIPT_CONFIG Portable paths and frozen parameters for the release.
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
manifest = fullfile(root, 'recordings.csv');
assert(isfile(manifest), 'emgHR:manifest', ...
    'Create recordings.csv from recordings.example.csv in %s.', root);
T = readtable(manifest, 'Delimiter', ',', 'TextType', 'string', ...
    'VariableNamingRule', 'preserve');
required = {'id','file','include_analysis'};
assert(all(ismember(required, T.Properties.VariableNames)), ...
    'emgHR:manifestColumns', ...
    'recordings.csv requires columns: id,file,include_analysis');
assert(~isempty(T) && numel(unique(T.id)) == height(T), ...
    'emgHR:manifestIDs', 'Recording IDs must be nonempty and unique.');

files = cell(height(T), 1);
for k = 1:height(T)
    path = char(T.file(k));
    if ~isfile(path) && ~startsWith(path, filesep) && ...
            isempty(regexp(path, '^[A-Za-z]:[\\/]', 'once'))
        path = fullfile(root, path);
    end
    assert(isfile(path), 'emgHR:sourceMissing', ...
        'Input recording not found: %s', path);
    files{k} = path;
end
analysis = logical(T.include_analysis);
assert(any(analysis), 'emgHR:noAnalysis', ...
    'Mark at least one recording include_analysis=1.');

C.version = 'github-release-2026-12-01';
C.detector_version = 'fixed-cheby2-p6-mm2.75-mask0.50-rr11x1.25-nodetectgap';
C.root = root;
C.code_dir = here;
C.data_dir = fullfile(root, 'data');
C.pooled_data_dir = C.data_dir;
C.result_dir = fullfile(root, 'results');
C.cache_dir = fullfile(root, 'cache');
C.all_ids = cellstr(T.id(:))';
C.all_files = files';
C.ids = C.all_ids;
C.files = C.all_files;
C.analysis_ids = C.all_ids(analysis);
C.analysis_files = C.all_files(analysis);
C.seed = 42;
C.win_s = 3;
C.bp_method = 'cheby2';
C.median_mult = 2.75;
C.prom_thr = 6;
C.frac_mask_max = 0.50;
C.rr_local_window_beats = 11;
C.rr_ratio_limit = 1.25;
C.ma_max_s = 15;
C.max_rr_outlier_fraction = 0.12;
if ~exist(C.result_dir, 'dir'), mkdir(C.result_dir); end
if ~exist(C.cache_dir, 'dir'), mkdir(C.cache_dir); end
end
