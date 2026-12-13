function [nprec, nburn] = raftery_lewis(x, q, r, s)
% Raftery and Lewis (1992) for each column of x: draws needed to estimate the quantile q with
% accuracy +-r and probability s (nprec), and draws to discard (nburn), in stored draws
[N,K] = size(x);  nprec = zeros(1,K);  nburn = nprec;  phi = norminv((1+s)/2);
sorted = sort(x);  pos = q*(N-1)+1;  f = floor(pos);
limit = sorted(f,:) + (pos-f)*(sorted(min(f+1,N),:)-sorted(f,:));
for j = 1:K
    z = x(:,j) <= limit(j);  k = 1;
    while k < N/10                             % thin until a first-order Markov chain is enough
        w = double(z(1:k:end));  m = numel(w)-2;
        c = reshape(accumarray(1+w(1:end-2)+2*w(2:end-1)+4*w(3:end),1,[8 1]),2,2,2);
        e = sum(c,3).*sum(c,1)./max(sum(c,[1 3]),1);  a = c>0;
        if 2*sum(c(a).*log(c(a)./e(a))) < 2*log(m), break, end
        k = k+1;
    end
    c = accumarray([1+w(1:end-1), 1+w(2:end)],1,[2 2]);
    alpha = c(1,2)/sum(c(1,:));  beta = c(2,1)/sum(c(2,:));  p = alpha+beta;
    nburn(j) = fix(k*(1 + log(p*0.001/max(alpha,beta))/log(abs(1-p))));
    nprec(j) = k*fix(1 + (2-p)*alpha*beta*phi^2/(p^3*r^2));
end
end