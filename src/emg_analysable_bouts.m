function keep=emg_analysable_bouts(emg,fs,periods,win_s)
% True for each bout (row of periods, s) in which the (gap-filled) EMG HR holds at
% least one complete win_s Welch window, placed exactly as welch_psd_periods does.
% Together with the coverage and RR-outlier gates, this requires at least
% one usable spectral window before a bout is included.
keep=false(size(periods,1),1);
for k=1:size(periods,1)
    [~,~,nw]=welch_psd_periods(emg,fs,periods(k,:),win_s,round(win_s*fs));
    keep(k)=nw>0;
end
end
