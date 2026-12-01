function [f,psd,n_windows,seconds]=welch_psd_periods(x,fs,periods,win_s,nfft)
% Welch PSD pooled over all windows that fit inside clean runs of periods.
% Windows never cross a period boundary or a NaN. Each window is linearly
% detrended and Hamming-tapered (periodic); one-sided density, units^2/Hz.
% nfft only zero-pads the grid; resolution is set by win_s.
x=double(x(:)); nw=round(win_s*fs); hop=round(nw/2);
if nargin<5||isempty(nfft), nfft=2^nextpow2(nw); end
nfft=max(nfft,nw); w=hamming(nw,'periodic');
f=(0:floor(nfft/2))'*fs/nfft; total=zeros(size(f));
n_windows=0; used=false(size(x));
for b=1:size(periods,1)
    i1=floor(periods(b,1)*fs)+1; i2=min(numel(x),floor(periods(b,2)*fs));
    if i2-i1+1<nw, continue; end
    good=isfinite(x(i1:i2)); d=diff([false;good;false]);
    on=find(d==1); off=find(d==-1)-1;
    for j=1:numel(on)
        for k=on(j):hop:off(j)-nw+1
            seg=detrend(x(i1-1+(k:k+nw-1)),'linear');
            total=total+periodogram(seg,w,nfft,fs,'onesided','psd');
            n_windows=n_windows+1; used(i1-1+(k:k+nw-1))=true;
        end
    end
end
psd=total/n_windows; if n_windows==0, psd=nan(size(f)); end
seconds=sum(used)/fs;
end
