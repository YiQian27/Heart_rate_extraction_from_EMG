function R=emg_only_quality_gate(hr,hr_time,peak_times,periods,params)
% EMG_ONLY_QUALITY_GATE  NREM HR quality control from EMG alone.
% Episode QC combines final-HR availability and physiological plausibility.
% Local RR instability is reported as a diagnostic, but is not applied a
% second time by default because the fixed detector already performs its
% 11-beat/1.25 local-RR cleanup. Recording sufficiency is simply a minimum
% number of usable episodes.
if nargin<5||isempty(params), params=struct(); end
cfg=struct( ...
    'min_coverage',pod(params,'min_coverage',0.80), ...
    'max_gap_s',pod(params,'max_gap_s',10), ...
    'hr_range_bpm',pod(params,'hr_range_bpm',[325 750]), ...
    'max_hr_outside_fraction',pod(params,'max_hr_outside_fraction',0.10), ...
    'rr_local_window_beats',pod(params,'rr_local_window_beats',11), ...
    'rr_ratio_limit',pod(params,'rr_ratio_limit',1.25), ...
    'max_rr_outlier_fraction',pod(params,'max_rr_outlier_fraction',0.12), ...
    'enforce_rr_outlier',pod(params,'enforce_rr_outlier',false), ...
    'min_usable_episodes',pod(params,'min_usable_episodes', ...
        pod(params,'min_available_episodes',10)));

hr=double(hr(:)); hr_time=double(hr_time(:)); peak_times=double(peak_times(:));
assert(numel(hr)==numel(hr_time),'emgQC:length','hr and hr_time must match.');
assert(size(periods,2)==2,'emgQC:periods','periods must be N-by-2 [t0 t1].');
dt=median(diff(hr_time)); n=size(periods,1); episode=(1:n)';
t0=periods(:,1); t1=periods(:,2); duration_s=t1-t0;
emg_coverage=nan(n,1); emg_max_missing_gap_s=nan(n,1);
hr_outside_fraction=nan(n,1); rr_outlier_fraction=nan(n,1);
n_rr=zeros(n,1);
for k=1:n
    ix=hr_time>=t0(k)&hr_time<t1(k); good=isfinite(hr(ix));
    emg_coverage(k)=mean(good);
    emg_max_missing_gap_s(k)=longest_run(~good)*dt;
    h=hr(ix); h=h(isfinite(h));
    if ~isempty(h)
        hr_outside_fraction(k)=mean(h<cfg.hr_range_bpm(1)|h>cfg.hr_range_bpm(2));
    end
    pt=peak_times(peak_times>=t0(k)&peak_times<t1(k)); rr=diff(pt);
    rr=rr(isfinite(rr)&rr>=0.060&rr<=0.240); n_rr(k)=numel(rr);
    if numel(rr)>=3
        local_rr=movmedian(rr,cfg.rr_local_window_beats);
        rr_outlier_fraction(k)=mean(abs(log(rr./local_rr))>log(cfg.rr_ratio_limit));
    end
end
available=emg_coverage>=cfg.min_coverage & ...
    emg_max_missing_gap_s<=cfg.max_gap_s & n_rr>=3;
episode_qc_pass=available & ...
    hr_outside_fraction<=cfg.max_hr_outside_fraction;
if cfg.enforce_rr_outlier
    episode_qc_pass=episode_qc_pass & ...
        rr_outlier_fraction<=cfg.max_rr_outlier_fraction;
end
n_available=sum(available); n_pass=sum(episode_qc_pass);
if n_available>0, episode_pass_fraction=n_pass/n_available;
else, episode_pass_fraction=NaN; end
recording_qc_pass=n_pass>=cfg.min_usable_episodes;
episodes=table(episode,t0,t1,duration_s,emg_coverage,emg_max_missing_gap_s, ...
    hr_outside_fraction,rr_outlier_fraction,n_rr,available,episode_qc_pass);
R=struct('episodes',episodes,'n_available_episodes',n_available, ...
    'n_pass_episodes',n_pass,'episode_pass_fraction',episode_pass_fraction, ...
    'recording_qc_pass',recording_qc_pass,'cfg',cfg);
end

function n=longest_run(x)
d=diff([false;x(:);false]); n=max([0;find(d==-1)-find(d==1)]);
end
function v=pod(s,f,d), if isfield(s,f), v=s.(f); else, v=d; end, end
