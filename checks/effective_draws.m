function ess = effective_draws(x)
% Number of independent draws with the same precision as each column of x (Geyer, 1992). The
% window adapts to the persistence of the series. The inefficiency factor of the appendix
% looks only sqrt(N) lags ahead, so it can never exceed about sqrt(N): with slow chains it
% would be too optimistic
[N,k] = size(x);  x = x - mean(x);  F = fft(x, 2^nextpow2(2*N));  c = real(ifft(abs(F).^2));  ess = zeros(1,k);
for i = 1:k
    rho = c(1:N,i)/c(1,i);  pair = rho(1:2:N-1) + rho(2:2:N);
    last = find(pair<=0,1) - 1;  if isempty(last), last = numel(pair); end
    ess(i) = min(N, N/max(2*sum(cummin(pair(1:last)))-1, 1/N));
end
end