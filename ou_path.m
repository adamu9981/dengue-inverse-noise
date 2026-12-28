function Y = ou_path(Z, th, sd, H)
% OU_PATH  Path of the stationary OU process from standard normal numbers Z (columns); th, sd scalars or one per column.
if nargin < 4, H = 7; end
N = size(Z,1); B = size(Z,2); r = exp(-H*th(:)'); s = sd(:)'; e = bsxfun(@times,Z,s.*sqrt(1-r.^2)); e(1,:) = s.*Z(1,:);
if numel(r) == 1, Y = filter(1,[1 -r],e)-s^2/2; return; end
Y = e; for k = 2:N, Y(k,:) = r.*Y(k-1,:)+e(k,:); end
Y = bsxfun(@minus,Y,s.^2/2); if numel(s) ~= B, error('size'); end
end
