function R = impulse_responses(M, C, dates, H)
% Responses to one-standard-deviation shocks in the units of the data (variables x shocks x
% months 0..H x dates x draws). dates: positions in M.dates. The covid scale is not included
N = size(C.B,3);  D = numel(dates);  R = zeros(M.n,M.R.s,H+1,D,N);
for i = 1:N
    L = covariance_factors(M, double(C.z(:,dates,i)), zeros(M.n,D));
    Psi = response_matrices(M, double(C.B(:,dates,i)), H);
    R(:,:,:,:,i) = permute(pagemtimes(Psi,'transpose',pagemtimes(L,double(C.Q(:,:,dates,i))),'none'),[1 2 4 3]) .* M.scale';
end
end