function [acf, ineff] = chain_statistics(x, lag)
% Autocorrelation at the given lag and inefficiency factor (Bartlett window of sqrt(N) lags,
% as in the appendix) for each column of x
N = size(x,1);  x = x - mean(x);  H = max(lag, round(sqrt(N)));
F = fft(x, 2^nextpow2(2*N));  c = real(ifft(abs(F).^2));  rho = c(1:H+1,:)./c(1,:);
K = round(sqrt(N));  w = 1-(1:K)'/(K+1);
acf = rho(lag+1,:);  ineff = 1 + 2*sum(w.*rho(2:K+1,:),1);
end