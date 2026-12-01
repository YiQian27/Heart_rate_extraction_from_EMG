function f = emg_rr_outlier_fraction(peak_times, periods, C)
% Fraction of RR intervals in each [t0,t1) period whose ratio to the local
% median (C.rr_local_window_beats beats) exceeds C.rr_ratio_limit either way.
% EMG-only: computed on the RAW detected train (E.peak_times), the same
% quantity as rr_outlier_fraction in emg_only_quality_gate. Extra beats
% split one RR into two short ones, so this flags spurious detections that a
% coverage gate cannot see. NaN when a period holds fewer than 3 RR.
if nargin < 3, C = manuscript_config(); end
pk = sort(peak_times(:)); f = nan(size(periods,1),1);
for k = 1:size(periods,1)
    q = pk(pk>=periods(k,1) & pk<periods(k,2));
    rr = diff(q); rr = rr(rr>=0.060 & rr<=0.240);
    if numel(rr) < 3, continue; end
    lr = movmedian(rr, C.rr_local_window_beats);
    f(k) = mean(abs(log(rr./lr)) > log(C.rr_ratio_limit));
end
end
