function [t, power, fs] = sigma_power_trace(file)
%SIGMA_POWER_TRACE Log10 EEG sigma power at approximately 50 Hz.
S = load(file, 'EEG', 'EEG_fs');
fs0 = double(S.EEG_fs);
ds = max(1, round(fs0/50));
eeg = resample(double(S.EEG(:)), 1, ds);
fs = fs0/ds;
t = (0:numel(eeg)-1)'/fs;
power = abs(hilbert(bandpass(eeg, [10 15], fs))).^2;
power = movmean(power, max(1, round(0.5*fs)), 'Endpoints', 'shrink');
power = log10(max(power, realmin));
end
