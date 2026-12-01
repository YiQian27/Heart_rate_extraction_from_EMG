function R = sigma_hr_xcorr()
%SIGMA_HR_XCORR Duration-weighted EEG sigma--EMG HR cross-correlation.
C = manuscript_config();
curves = cell(0,1); qc_rows = cell(0,1);
for i = 1:numel(C.analysis_ids)
    P = load_emg_recording(C.analysis_ids{i});
    periods = nrem_ma_bouts(P.hyp, C.ma_max_s);
    periods = periods(periods(:,2)-periods(:,1) >= 60, :);
    qcfg = struct('min_coverage', 0.80, 'max_gap_s', 10, ...
        'hr_range_bpm', [325 750], 'max_hr_outside_fraction', 0.10, ...
        'rr_local_window_beats', C.rr_local_window_beats, ...
        'rr_ratio_limit', C.rr_ratio_limit, ...
        'max_rr_outlier_fraction', C.max_rr_outlier_fraction, ...
        'enforce_rr_outlier', true, 'min_usable_episodes', 10);
    Q = emg_only_quality_gate(P.hr, P.t, P.peak_times, periods, qcfg);
    long = periods(periods(:,2)-periods(:,1) >= 240, :);
    Qlong = emg_only_quality_gate(P.hr, P.t, P.peak_times, long, qcfg);
    selected = periods(Q.episodes.episode_qc_pass, :);

    [sigma_t, sigma, sigma_fs] = sigma_power_trace(P.file); %#ok<ASGLU>
    hr = nan(size(P.hr));
    for b = 1:size(selected,1)
        ix = P.t >= selected(b,1) & P.t <= selected(b,2);
        hr(ix) = fillmissing(P.hr(ix), 'linear', 'EndValues', 'nearest');
    end
    nlag = round(30*sigma_fs);
    lags = (-nlag:nlag)'/sigma_fs;
    r = nan(size(lags));
    if ~isempty(selected)
        [value, lag_value] = weighted_xcorr_periods( ...
            sigma, sigma_fs, hr, P.fs, selected, nlag);
        if numel(value) == numel(lags)
            r = value(:); lags = lag_value(:);
        end
    end
    curves{end+1,1} = table( ...
        repmat(string(P.id),numel(lags),1), lags, r, ...
        repmat(Qlong.recording_qc_pass,numel(lags),1), ...
        'VariableNames', {'mouse','lag_s','r','included'}); %#ok<AGROW>
    qc_rows{end+1,1} = table(string(P.id), ...
        size(periods,1), size(selected,1), Qlong.n_pass_episodes, ...
        Qlong.recording_qc_pass, 'VariableNames', ...
        {'mouse','candidate_episodes','accepted_episodes', ...
        'accepted_long_episodes','included'}); %#ok<AGROW>
end
R = struct('curves',vertcat(curves{:}), 'recording_qc',vertcat(qc_rows{:}));
writetable(R.curves, fullfile(C.result_dir,'sigma_hr_xcorr.csv'));
writetable(R.recording_qc, fullfile(C.result_dir,'sigma_hr_xcorr_qc.csv'));
end
