function stochastic_threshold_dengue
% Section 4: effect of environmental noise on the dengue model (constant climate).
%   (a) stochastic invasion threshold R0c: simulation vs weak-noise formula
%   (b) spectrum of noise-sustained oscillations: formula vs simulation
%   (c) sample paths below the Hopf threshold
% Base MATLAB only. Time unit: day.
rng(1);
T = 28; briere = @(k,T0,Tm) k*T*(T-T0)*sqrt(Tm-T);   % Mordecai et al. (2017), S2 Text, Table B
p.muh = 1/(70*365); p.nu = 1/5+p.muh; p.n = 3; p.R0 = 2.5; p.K = 7e5*0.1;
p.muv = 1/(-0.148*(T-9.16)*(T-37.73));
p.kap = p.n*briere(6.65e-5,10.68,45.90);
p.bv  = briere(2.02e-4,13.35,40.08)*briere(4.91e-4,12.22,37.46);
p.q   = p.kap/(p.kap+p.muv);
p.bh  = p.R0^2*p.muv*p.nu/(p.bv*p.q^p.n);
k = [p.nu, (p.kap+p.muv)*ones(1,p.n), p.muv];        % exit rates of the infection cycle

figure('Color','w','Position',[80 80 1150 340]);
%% (a) threshold
subplot(1,3,1); hold on; box off
lags = [7 20 65 200]; col = [132 185 243; 74 148 234; 31 102 189; 15 58 120]/255;
sty = {'-','--','-.',':'}; sds = [0.5 0.75 1.0]; ss = linspace(0,1.1,50); h = zeros(1,4); leg = cell(1,4);
fprintf('1/theta   sqrt(v)  R0c simulated   R0c formula   upper bound\n');
for a = 1:4
    th = 1/lags(a);
    br = 1/(th*sum(1./k)) - 1/(prod(1+th./k)-1);     % bracket in the weak-noise formula
    h(a) = plot(ss,exp(ss.^2*br/2),sty{a},'Color',col(a,:),'LineWidth',1.8); leg{a} = sprintf('1/\\theta = %d days',lags(a));
    for sd = sds
        v = sd^2; R = exp(linspace(0,v/4,6)*1.02);
        lam = lyapunov(k,th,v,R);
        Rc = interp1(lam,R,0);
        plot(sd,Rc,'o','Color',col(a,:),'MarkerSize',5);
        fprintf('%6d  %6.2f  %12.3f  %12.3f  %12.3f\n',lags(a),sd,Rc,exp(v*br/2),exp(v/4));
    end
end
xlabel('noise standard deviation \surd v'); ylabel('threshold R_{0,c}'); title('(a)');
legend(h,leg,'Location','northwest'); legend boxoff

%% (b) spectrum
subplot(1,3,2); hold on; box off
P = logspace(log10(0.5),log10(20),3000); w = 2*pi./(P*365.25);
E = [0 1.4 1.4 1.4]; L = [20 20 50 65]; col = [119 119 119; 132 185 243; 37 125 224; 15 74 150]/255; sty = {'-','-','--','-.'};
fprintf('\n  E   1/theta   peak period (years)\n');
for a = 1:4
    S = spectrum(p,w,E(a),L(a),365,1); plot(P,S,sty{a},'Color',col(a,:),'LineWidth',1.8);
    [~,j] = max(S); fprintf('%4.1f  %5d  %12.2f\n',E(a),L(a),P(j));
end
set(gca,'XScale','log','YScale','log','XTick',[.5 1 2 5 10 20]); axis([.5 20 1 1e11]);
set(gca,'XTickLabel',{'0.5','1','2','5','10','20'});
xlabel('period (years)'); ylabel('spectral density S_Y / v (days)'); title('(b)');
legend({'no control','1/\theta = 20 days','1/\theta = 50 days','1/\theta = 65 days'},'Location','northwest'); legend boxoff
% check against the full nonlinear model, weak noise
J = simulate(p,1.4,20,365,0.1,80,100); X = log(J); N = size(X,1);
X = X-repmat(mean(X,1),N,1); hw = 0.5-0.5*cos(2*pi*(0:N-1)'/(N-1));
F = fft(X.*repmat(hw,1,size(X,2))); Ps = mean(abs(F).^2,2)*7/sum(hw.^2);
jj = (4:120)'; om = 2*pi*(jj-1)/(N*7);
fprintf('Median ratio simulated / theoretical spectrum (1/theta = 20 d, sqrt(v) = 0.1): %.2f\n', ...
    median(Ps(jj)./spectrum(p,om,1.4,20,365,0.01)));

%% (c) sample paths
subplot(1,3,3); hold on; box off
J1 = simulate(p,1.4,50,365,0.3,20,1); J2 = simulate(p,1.4,20,365,0.3,20,1); t = (0:numel(J1)-1)*7/365.25;
plot(t,J1,'Color',[244 114 48]/255,'LineWidth',1.4); plot(t,J2,'Color',[37 125 224]/255,'LineWidth',1.4);
xlim([0 20]); ylim([0 1.3*max(J1)]); xlabel('time (years)'); ylabel('J (cases per 10^5 per week)'); title('(c)');
legend({'1/\theta = 50 days','1/\theta = 20 days'},'Location','northeast'); legend boxoff
if exist('exportgraphics','file') || exist('exportgraphics','builtin')
    exportgraphics(gcf,'fig_stochastic.pdf','ContentType','vector');
else
    print('-dpdf','fig_stochastic.pdf');
end
end

function lam = lyapunov(k,th,v,R)
% Top Lyapunov exponent of the linearised infected system for each R0 in R.
% M independent noise paths, the same paths for every R0; control variate = time mean of y.
M = 400; dt = 0.25; Q = round(20000/dt); burn = round(400/dt); m = numel(R); n = numel(k);
R2 = repmat(R(:).^2,1,M); u = ones(m,M,n); rho = exp(-th*dt/2); sd = sqrt(v*(1-rho^2));
y = sqrt(v)*randn(1,M); L = zeros(m,M); Y = 0;
for q = 1:Q+burn
    y1 = rho*y+sd*randn(1,M); y2 = rho*y1+sd*randn(1,M);
    g1 = R2.*repmat(exp(y1-v/2),m,1);                % midpoint rule
    v1 = u+dt/2*rate(u,R2.*repmat(exp(y-v/2),m,1),k);
    u  = u+dt*rate(v1,g1,k);
    if q>burn, Y = Y+mean(y1); end
    if mod(q,40)==0 || q==burn
        s = sum(u,3); if q>burn, L = L+log(s); end
        u = u./repmat(s,[1 1 n]);
    end
    y = y2;
end
% derivative of the growth rate with respect to ln(beta_h), used in the control variate
c = zeros(m,1);
for r = 1:m
    f = @(g) sum(log(1+g./k))-2*log(R(r))+v/2; g = fzero(f,[-min(k)*(1-1e-9) 5]); c(r) = 1/sum(1./(k+g));
end
lam = (mean(L,2)/(Q*dt)-c*Y/Q)';
end

function d = rate(u,g,k)
n = numel(k); d = zeros(size(u)); d(:,:,1) = k(1)*(g.*u(:,:,n)-u(:,:,1));
for j = 2:n, d(:,:,j) = k(j)*(u(:,:,j-1)-u(:,:,j)); end
end

function i = prevalence(p,E)
f = @(y) 2*log(p.R0)-E+log(p.muv/(p.muv+p.bv*y*p.muh/p.nu))+log(1-y); i = p.muh/p.nu*fzero(f,[1e-10 1-1e-12]);
end

function S = spectrum(p,w,E,L,tauc,v)
z = 1i*w; th = 1/L; i = prevalence(p,E); s = 1-p.nu*i/p.muh; K = p.kap+p.muv;
H = p.nu./(z+p.nu).*(K./(z+K)).^p.n.*p.muv./(z+p.muv+p.bv*i);
D = 1+p.nu*i/s./(z+p.muh)+E./((1+z*L).*(1+tauc*z))-H;
S = 2*th*v./((th^2+w.^2).*abs(D).^2);
end

function J = simulate(p,E,L,tauc,sdx,years,M)
% Full nonlinear stochastic model; returns weekly incidence J after a 40-year burn-in
dt = 0.25; th = 1/L; v = sdx^2; i0 = prevalence(p,E); c0 = p.K*p.nu*i0; eta = E/c0; K = p.kap+p.muv;
s = (1-p.nu*i0/p.muh)*ones(1,M); i = i0*ones(1,M); lv = p.bv*i0; sv = p.muv/(p.muv+lv);
e = lv*sv/K*(p.q.^(0:p.n-1)')*ones(1,M); iv = p.q^p.n*lv*sv/p.muv*ones(1,M); c = c0*ones(1,M);
xc = -E*ones(1,M); y = sdx*randn(1,M); a = exp(-th*dt); b = sdx*sqrt(1-a^2);
N0 = round(40*365.25/dt); N = N0+round(years*365.25/dt); J = zeros(ceil((N-N0)/28),M); r = 0;
for q = 1:N
    f = p.bh*exp(y-v/2+xc).*iv.*s;
    if q>N0 && mod(q-N0-1,28)==0, r = r+1; J(r,:) = p.K*f; end
    ds = p.muh*(1-s)-f; di = f-p.nu*i;
    de = [p.bv*i.*(1-sum(e,1)-iv); p.kap*e(1:end-1,:)]-K*e; dv = p.kap*e(end,:)-p.muv*iv;
    dc = (p.K*f-c)/tauc; dx = -th*(xc+eta*c);
    s = s+dt*ds; i = i+dt*di; e = e+dt*de; iv = iv+dt*dv; c = c+dt*dc; xc = xc+dt*dx; y = a*y+b*randn(1,M);
end
J = J(1:r,:);
end
