function v = weighted_quantile(x, w, p)
[x,k] = sort(x(:)); w = w(:); c = cumsum(w(k)); [c,u] = unique(c); x = x(u); v = interp1(c,x,min(max(p,c(1)),c(end)));
end
