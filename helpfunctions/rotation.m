function Q = rotation(M, X)
% First s columns of a rotation from normal numbers X (n x s x N): Gram-Schmidt on the
% elements allowed by the zero restrictions. X ~ N(0,I) gives Q uniform given the zeros.
X = X .* M.R.mask;  Q = zeros(size(X));
for i = 1:M.R.s
    j = M.R.order(i);  v = X(:,j,:);
    for rep = 1:2                                  % twice, for accuracy
        for l = M.R.order(1:i-1), v = v - Q(:,l,:).*sum(Q(:,l,:).*v,1); end
    end
    Q(:,j,:) = v ./ sqrt(sum(v.^2,1));
end
end