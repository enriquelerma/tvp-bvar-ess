function v = restriction_gaps(M, G, L, Q)
% Value of every sign restriction (restrictions x dates); satisfied if positive
I = pagemtimes(L, Q);
v = reshape(sum(G.*I(:,M.R.shock,:),1), M.R.nr, size(I,3));
end