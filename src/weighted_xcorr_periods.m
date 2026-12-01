function [mean_cc_weighted,lags_sec,lag_at_max,cc1_clean,lags_clean]=weighted_xcorr_periods(signal1,frequency1,signal2,frequency2,period,TimeLagInSamples)
% Duration-weighted xcorr using the project's unity() normalization.
cc1=[]; lags=[]; weights=[];
for i=1:size(period,1)
    a1=max(1,round(period(i,1)*frequency1+1)); z1=min(numel(signal1),round(period(i,2)*frequency1));
    a2=max(1,round(period(i,1)*frequency2+1)); z2=min(numel(signal2),round(period(i,2)*frequency2));
    if z1<=a1 || z2<=a2, continue; end
    x=signal1(a1:z1); y=signal2(a2:z2);
    y=interp1(1:numel(y),y,linspace(1,numel(y),numel(x)),'linear');
    if any(~isfinite(x))||any(~isfinite(y)), continue; end
    [c,l]=xcorr(unity(x(:)),unity(y(:)),round(TimeLagInSamples),'unbiased');
    cc1(end+1,:)=c; lags(end+1,:)=l; weights(end+1)=period(i,2)-period(i,1); %#ok<AGROW>
end
if isempty(cc1), mean_cc_weighted=NaN; lags_sec=NaN; lag_at_max=NaN; cc1_clean=[]; lags_clean=[]; return; end
weights=weights(:)/sum(weights); mean_cc_weighted=weights'*cc1;
cc1_clean=cc1; lags_clean=lags; lags_sec=lags(1,:)/frequency1;
[~,ix]=max(mean_cc_weighted); lag_at_max=lags_sec(ix);
end
