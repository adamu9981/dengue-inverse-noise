function v = quantiles(x, p)
% QUANTILES  Sample quantiles by linear interpolation, along the first dimension.
if size(x,1) == 1, x = x(:); end
n = size(x,1); x = sort(x,1); h = (n-1)*p(:)+1; l = min(floor(h),n); u = min(l+1,n); f = h-l; v = bsxfun(@times,x(l,:),1-f)+bsxfun(@times,x(u,:),f);
end
