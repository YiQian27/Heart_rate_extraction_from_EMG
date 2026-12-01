function E = get_emg_hr(id,force,overrides)
% Run the fixed detector and cache an EMG-only 10 Hz HR trace with NaN gaps.
%
% The time grid is determined from the EMG recording itself.
if nargin < 2, force = false; end
if nargin < 3 || isempty(overrides), overrides = struct(); end
C = manuscript_config();
idx = find(strcmp(C.all_ids,id),1);
assert(~isempty(idx),'get_emg_hr:id','Unknown animal %s',id);
source_file = C.all_files{idx};
source_signature = emg_source_signature(source_file);
cache_dir = pod(overrides,'cache_dir',C.cache_dir);
if ~exist(cache_dir,'dir'), mkdir(cache_dir); end
cache = fullfile(cache_dir,[id '_emg_hr.mat']);

% Effective detection parameters. These must be part of the cache identity:
% a trace produced with a different filter/prom_thr/median_mult/frac_mask_max
% is a different product and must not be silently reused.
p = struct('do_plot',false,'random_seed',C.seed,'win_s',C.win_s, ...
    'bp_method',pod(overrides,'bp_method',C.bp_method), ...
    'median_mult',pod(overrides,'median_mult',C.median_mult), ...
    'prom_thr',pod(overrides,'prom_thr',C.prom_thr), ...
    'frac_mask_max',pod(overrides,'frac_mask_max',C.frac_mask_max), ...
    'rr_local_window_beats',pod(overrides,'rr_local_window_beats',C.rr_local_window_beats), ...
    'rr_ratio_limit',pod(overrides,'rr_ratio_limit',C.rr_ratio_limit));

if ~force && isfile(cache)
    S = load(cache,'E');
    current = isfield(S.E,'source_signature') ...
        && strcmp(S.E.source_signature,source_signature) ...
        && isfield(S.E,'detector_version') ...
        && strcmp(S.E.detector_version,C.detector_version);
    cache_params=struct();
    if isfield(S.E,'params'), cache_params=S.E.params; end
    if isstruct(cache_params) && isequaln(orderfields(cache_params),orderfields(p)) ...
            && current
        E = S.E;
        return
    end
end

% Guard against a different RRIntervals implementation on the MATLAB path.
rr_path = which('RRIntervals');
if ~strcmp(fileparts(rr_path), C.code_dir)
    error('get_emg_hr:shadowed', ...
        ['RRIntervals resolves to\n  %s\nbut this repository requires\n  %s\n' ...
         'Put this repository''s src directory first on the MATLAB path.'], ...
        rr_path, fullfile(C.code_dir,'RRIntervals.m'));
end

S = load(source_file,'EMG','EMG_fs');
emg = double(S.EMG(:)); fs = double(S.EMG_fs);
t = (0:numel(emg)-1)'/fs;
[rr,rr_time,~,~,peak_times,noisy] = RRIntervals(id,emg,t,fs,p);
time = (0:0.1:t(end))';
if numel(rr_time)>=2
    hr = interp1(rr_time(:),60./rr(:),time,'linear',NaN);
else
    hr = nan(size(time));
end
for q = 1:size(noisy,1)
    hr(time>=noisy(q,1) & time<=noisy(q,2)) = NaN;
end
E = struct('id',id,'analysis_version',C.version, ...
    'detector_version',C.detector_version, ...
    'source_signature',source_signature,'time',time, ...
    'hr',hr(:),'peak_times',peak_times(:),'noisy_intervals',noisy, ...
    'coverage',mean(isfinite(hr)),'params',p);
save(cache,'E','-v7.3');
end

function sig = emg_source_signature(file)
d = dir(file);
assert(isscalar(d),'get_emg_hr:source','Cannot identify EMG source %s',file);
sig = sprintf('%d|%.12f',d.bytes,d.datenum);
end

function v=pod(s,f,d)
if isfield(s,f), v=s.(f); else, v=d; end
end
