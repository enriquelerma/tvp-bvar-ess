function s = draw_covid_scale(M, s)
% Covid parameters one by one by slice sampling (Neal, 2003). Priors of Lenza and Primiceri:
% Pareto(1,1) for the three scales, Beta with mode 0.8 and sd 0.2 for the decay
e = residuals(M, s) .* s.c;
u = reshape(sum(s.Li.*reshape(e,1,M.n,M.T),2),M.n,M.T);
q = sum(u.^2,1);  t = M.covid_start:M.T;
for i = 1:4
    x = s.covid(i);  level = logpost(x) + log(rand);
    if i<4, lo = 1;  hi = 2*x;  while logpost(hi) > level, hi = 2*hi; end
    else,   lo = 0;  hi = 1; end
    while true
        new = lo + (hi-lo)*rand;
        if logpost(new) > level, break, end
        if new < x, lo = new; else, hi = new; end
    end
    s.covid(i) = new;
end
s.c = covid_scale(M, s.covid);

    function l = logpost(value)
        theta = s.covid;  theta(i) = value;
        c = covid_scale(M, theta);  c = c(t);
        l = -M.n*sum(log(c)) - sum(q(t)./c.^2)/2 - 2*sum(log(theta(1:3))) + 2*log(theta(4)) + 0.5*log(1-theta(4));
    end
end