function P = setup_dengue(varargin)
% SETUP_DENGUE  Data, climate inputs and settings of the dengue model.
%   P = setup_dengue('name',value,...)     names and default values: see "o" below.
% Reads data/national_weekly.csv and data/climate_2015_2025.csv.
o = struct('start','2016-01-03','stop','2023-12-31', ...  % observation window
    'rho',.1, ...          % reporting fraction
    'gam',1/5, ...         % human recovery rate (1/day)
    'ns',3, ...            % number of stages of the extrinsic incubation period
    'lag',56, ...          % climate lag (days)
    'life',1, ...          % factor for the mosquito lifespan
    'covid',true, ...      % include the stringency index
    'index','stringency', ... % or 'school_closing_level'
    'drop',{{}}, ...       % {first,last}: weeks starting between these dates are not used
    'separate',false, ...  % separate recovery rate after control (18th parameter)
    'recruit',false, ...   % recruitment version of the mosquito equations (numerical solver only)
    'cases',[], ...        % replaces the reported cases
    'season_after',[]);    % after this date (datenum) climate is replaced by its mean seasonal cycle
for k = 1:2:numel(varargin)
    if ~isfield(o,varargin{k}), error('Unknown option %s', varargin{k}); end
    o.(varargin{k}) = varargin{k+1};
end
P = o; D = read_data(); n = D.week; c = D.climate; dn = @(s) datenum(s,'yyyy-mm-dd');
t0 = dn(o.start); t1 = dn(o.stop); P.t0 = t0; P.nd = t1-t0+1; days = (t0:t1)';
% ---- climate: mean seasonal cycle of the fitting period, standardisation, lag ----
wk = @(d) min(floor(dayofyear(d)/7),51); tr = c.start >= dn('2015-11-29') & c.start < dn('2024-01-01');
cyc = @(x) accumarray(wk(c.start(tr))+1, x(tr), [52 1], @mean); cT = cyc(c.T); cR = cyc(c.R);
mT = mean(c.T(tr)); sT = std(c.T(tr)); mR = mean(c.R(tr)); sR = std(c.R(tr));
if ~isempty(o.season_after)
    f = c.start+6 > o.season_after; c.T(f) = cT(wk(c.start(f))+1); c.R(f) = cR(wk(c.start(f))+1);
end
pre = (dn('2009-12-06'):7:dn('2015-11-22'))'; tm = [pre; c.start]+3;
sT0 = [cT(wk(pre)+1); c.T]; sR0 = [cR(wk(pre)+1); c.R];
at = @(s,d) interp1(tm,s,min(max(d,tm(1)),tm(end)));
P.R = (at(sR0,days-o.lag)-mR)/sR; P.T = (at(sT0,days-o.lag)-mT)/sT;
P.pre = 900; P.air = at(sT0,(t0-P.pre:t1)');
% ---- reported cases and reporting intervals ----
u = n.start >= t0 & n.stop <= t1; ws = n.start(u); C = n.total(u);
z = n.stringency(u)/100; if strcmp(o.index,'school_closing_level'), z = n.school(u)/3; end
z(isnan(z)) = 0; [~,j] = histc(days,[ws; Inf]); P.Z = zeros(P.nd,1); P.Z(j>0) = z(j(j>0)); if ~o.covid, P.Z(:) = 0; end
if ~isempty(o.cases), C = o.cases(:); end
P.C = C; P.oend = n.stop(u)-t0+1; P.len = diff([0; P.oend]); P.no = numel(C); P.keep = true(P.no,1); P.ws = ws;
for y = 2015:2027, q = datenum(y,1,1)-t0; P.keep(P.oend >= q-28 & P.oend <= q+8) = false; end     % New Year weeks
if ~isempty(o.drop), P.keep(ws >= dn(o.drop{1}) & ws <= dn(o.drop{2})) = false; end
P.pop = 6.6e7; P.K = 7e5*o.rho; om = 2*pi/365.25; a = om*(t0-datenum(2000,1,1)+(0:P.nd-1)');
P.S = [sin(a) cos(a) sin(2*a) cos(2*a)];
% ---- one more day, so that the daily grid runs from 0 to nd ----
e = @(x) [x; x(end,:)]; P.R = e(P.R); P.T = e(P.T); P.Z = e(P.Z); P.S = e(P.S);
nd = P.nd; P.N = floor((nd+6)/7)+1; N = P.N; d = (0:nd)'; k = min(floor(d/7),N-2); fr = (d-7*k)/7;
P.Q = sparse([d+1; d+1],[k+1; k+2],[1-fr; fr],nd+1,N); P.node = min((0:N-1)'*7,nd)+1;
P = set_cases(P,P.C);
% ---- parameters: prior means and standard deviations on the transformed scale ----
P.names = {'ln M0','alpha_R','alpha_T','alpha_Z','ln theta','ln sqrt(v)','ln eta','ln tau_c','ln phi', ...
    'logit s_h(0)','ln i_h(0)','ln c(0)','beta_1','beta_1p','beta_2','beta_2p','ln tau_T'};
P.pm = [0 0 0 0 log(1/30) log(.4) log(.5) log(200) log(50) 0 log(1e-4) log(2.28) 0 0 0 0 log(30)]';
P.ps = [2 1 1 1 1.5 1 1.5 1.5 1.5 1.5 2 .7 .5 .5 .5 .5 1]';
P.free = true(17,1);
if o.separate, P.pm(18) = -log(30); P.ps(18) = 1.5; P.free(18) = true; P.names{18} = 'ln theta_c'; end
end
function y = dayofyear(d), v = datevec(d); y = d - datenum(v(:,1),1,1) + 1; end
