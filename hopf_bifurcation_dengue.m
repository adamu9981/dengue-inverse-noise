function hopf_bifurcation_dengue
% Hopf bifurcation caused by reactive vector control (deterministic skeleton).
% Reproduces Figure 1 of the manuscript and checks:
%   (1) the closed-form Hopf curve against the eigenvalues of the full Jacobian,
%   (2) the analytic threshold  1/theta > T/E + m/T  (long control memory),
%   (3) the first Lyapunov coefficient (negative = supercritical, stable cycles).
% Base MATLAB only (no toolboxes). Time unit: day.

%% ---------------- Parameters ----------------
par.Temp = 28;          % temperature (deg C)
par.R0   = 2.5;         % basic reproduction number
par.n    = 3;           % number of EIP stages
par.muh  = 1/(70*365);  % human birth/death rate
par.gam  = 1/5;         % human recovery rate
par.rho  = 0.1;         % reporting fraction (illustrative)
recov    = 90;          % 1/theta, vector recovery time (days)
tauc     = 365;         % control memory (days)
par = traits(par);
fprintf('EIP = %.1f d, adult lifespan = %.1f d\n', 1/par.pdr, 1/par.muv);

%% ---------------- (a) Hopf curves in the (tau_c, 1/theta) plane ----------------
w = logspace(-4.5,-1,20000);
figure('Color','w','Position',[80 80 1150 340]);
subplot(1,3,1); hold on; box off
Elist = [1.0 1.4 1.8]; sty = {'-','--','-.'};
col = [132 185 243; 37 125 224; 15 74 150]/255; h = zeros(1,3); leg = cell(1,3);
for k = 1:3
    eq = equilibrium(par,'E',Elist(k));
    [a,b] = hopf_curve(par,eq,w);
    a = a(~isnan(a));  b = b(~isnan(b));   % the branches (b,a) and (a,b) meet at a = b
    h(k) = plot([b fliplr(a)],[a fliplr(b)],sty{k},'Color',col(k,:),'LineWidth',1.8);
    leg{k} = sprintf('{\\itE} = \\eta{\\itc}* = %.1f',Elist(k));
end
set(gca,'XScale','log','YScale','log'); axis([20 2000 5 2000]);
text(350,800,'cycles'); text(24,60,'stable');
xlabel('control memory \tau_c (days)'); ylabel('vector recovery time 1/\theta (days)');
legend(h,leg,'Location','southwest'); legend boxoff; title('(a)');

%% ---------------- Checks at selected Hopf points ----------------
fprintf('\n   E    tau_c  1/theta(exact)  1/theta(formula)  |eig-iw|/w   Lyapunov l1\n');
for k = 1:3
    eq = equilibrium(par,'E',Elist(k));
    [a,b] = hopf_curve(par,eq,w);
    for target = [365 1095]
        [~,j] = min(abs(b-target));             % NaN entries are ignored by min
        [err,l1] = lyapunov(par,eq,a(j),b(j),w(j));
        fprintf('%5.2f  %6.0f  %10.1f  %14.1f  %14.1e  %12.3e\n', ...
            eq.E,b(j),a(j),threshold(par,eq),err,l1);
    end
end

%% ---------------- Hopf point in eta for the chosen lags ----------------
g  = @(E) maxre(par,equilibrium(par,'E',E),recov,tauc);
Eg = linspace(0.05,0.98*2*log(par.R0),60); s = arrayfun(g,Eg);
j  = find(s(1:end-1)<0 & s(2:end)>0,1);
if isempty(j)
    fprintf('\nNo Hopf bifurcation in eta for these lags.\n');
else
    EH = fzero(g,Eg([j j+1])); eH = equilibrium(par,'E',EH);
    fprintf('\nHopf bifurcation at eta = %.3f (E = %.3f) for 1/theta = %g d, tau_c = %g d\n', ...
        eH.eta,EH,recov,tauc);
end

%% ---------------- (b) Bifurcation diagram ----------------
Es = [.3 .5 .7 .85 .9 .93 .96 1 1.05 1.1 1.2 1.3 1.4 1.5];
Es = Es*2*log(par.R0)/(2*log(2.5));             % rescale if R0 is changed
N = numel(Es); eta = zeros(1,N); cs = eta; lo = eta; hi = eta; un = false(1,N);
for k = 1:N
    eq = equilibrium(par,'E',Es(k)); eta(k) = eq.eta; cs(k) = eq.c;
    un(k) = maxre(par,eq,recov,tauc) > 0;
    if un(k)
        [~,J] = simulate(par,eq,recov,tauc,1500,40);
        lo(k) = min(J); hi(k) = max(J);
    end
end
subplot(1,3,2); hold on; box off
h1 = plot(eta(~un),cs(~un),'-','Color',col(2,:),'LineWidth',1.8);
h2 = plot(eta(un),cs(un),':','Color',[.4 .4 .4],'LineWidth',1.5);
h3 = plot(eta(un),hi(un),'o-','Color',[244 114 48]/255,'MarkerSize',4);
plot(eta(un),lo(un),'o-','Color',[244 114 48]/255,'MarkerSize',4);
xlabel('control strength \eta'); ylabel('J (cases per 10^5 per week)'); title('(b)');
if any(un) && any(~un)
    legend([h1 h2 h3],{'stable equilibrium','unstable equilibrium','cycle min / max'}, ...
        'Location','northwest'); legend boxoff
    ylim([0 1.5*max(hi)]);
end

%% ---------------- (c) Time series below and above the bifurcation ----------------
subplot(1,3,3); hold on; box off
for k = [3 11]
    eq = equilibrium(par,'E',Es(k));
    [t,J] = simulate(par,eq,recov,tauc,1500,15);
    if k==3, c = col(2,:); ls = '--'; else, c = [244 114 48]/255; ls = '-'; end
    plot(t-t(1),J,ls,'Color',c,'LineWidth',1.6);
    lab{1+(k>3)} = sprintf('\\eta = %.2f',eq.eta); %#ok<AGROW>
end
xlabel('time (years)'); ylabel('J (cases per 10^5 per week)'); title('(c)');
yl = ylim; ylim([0 1.3*yl(2)]); xlim([0 15]);        % room for the legend
legend(lab,'Location','north','Orientation','horizontal'); legend boxoff
print('-dpng','-r200','fig_hopf_matlab.png');
end

% =====================================================================
function par = traits(par)
% Thermal responses (Mordecai et al. 2017).
% Posterior means for Ae. aegypti, S2 Text, Table B of that paper.
T = par.Temp;
briere = @(k,T0,Tm) k*T*(T-T0)*sqrt(Tm-T);
par.a   = briere(2.02e-4,13.35,40.08);              % biting rate
par.pdr = briere(6.65e-5,10.68,45.90);              % 1/EIP
par.bh  = min(1,briere(8.49e-4,17.05,35.83));       % mosquito -> human
par.bv  = min(1,briere(4.91e-4,12.22,37.46));       % human -> mosquito
par.muv = 1/(-0.148*(T-9.16)*(T-37.73));            % 1/lifespan
par.nu  = par.gam + par.muh;
par.kap = par.n*par.pdr;
par.q   = par.kap/(par.kap+par.muv);
par.K   = 7e5*par.rho;                              % J in cases/1e5/week
par.betav = par.a*par.bv;
par.betah = par.R0^2*par.muv*par.nu/(par.betav*par.q^par.n);   % a*b_h*M0
par.M0    = par.betah/(par.a*par.bh);
end

function eq = equilibrium(par,type,val)
% Endemic equilibrium (Theorem 2), given eta or E = eta*c*
base = @(i) 2*log(par.R0) + log(par.muv./(par.muv+par.betav*i)) + log(1-par.nu*i/par.muh);
if strcmp(type,'E'), f = @(i) base(i)-val;
else,                f = @(i) base(i)-val*par.K*par.nu*i; end
up = par.muh/par.nu;
% solve in the scaled variable y = i/up for accuracy
i  = up*fzero(@(y) f(up*y),[1e-12 1-1e-12],optimset('TolX',1e-15));
eq.i = i;  eq.s = 1-par.nu*i/par.muh;  eq.c = par.K*par.nu*i;
if strcmp(type,'E'), eq.E = val; eq.eta = val/eq.c;
else,                eq.eta = val; eq.E = val*eq.c; end
eq.Lam = par.nu*i/eq.s;  eq.lamv = par.betav*i;
sv = par.muv/(par.muv+eq.lamv);
eq.e  = eq.lamv*sv/(par.kap+par.muv)*par.q.^(0:par.n-1)';
eq.iv = par.q^par.n*eq.lamv*sv/par.muv;
end

function [a,b] = hopf_curve(par,eq,w)
% Closed-form Hopf curve (Proposition 2): a <= b are the two lags 1/theta, tau_c
z = 1i*w;
H = par.nu./(z+par.nu) .* ((par.kap+par.muv)./(z+par.kap+par.muv)).^par.n ...
    .* par.muv./(z+par.muv+eq.lamv);
W = H - 1 - eq.Lam./(z+par.muh);
Q = eq.E./W;
S = imag(Q)./w;  P = (1-real(Q))./w.^2;  D = S.^2-4*P;     % sum and product
ok = S>0 & P>0 & D>=0;
r = nan(size(w)); r(ok) = sqrt(D(ok));
a = (S-r)/2; b = (S+r)/2;
end

function th = threshold(par,eq)
% Analytic threshold for long control memory (Theorem 4)
k = par.kap+par.muv;
T = 1/par.nu + par.n/k + 1/par.muv;                % mean of G
v = 1/par.nu^2 + par.n/k^2 + 1/par.muv^2;          % variance of G
th = T/eq.E + (T^2+v)/(2*T);
end

function A = jacobian_rel(par,eq,recov,tauc)
% Jacobian in relative coordinates (x absolute); order: s,i,e_1..e_n,iv,c,x
n = par.n; N = n+5; F = par.nu*eq.i; sv = 1-sum(eq.e)-eq.iv;
D = [eq.s; eq.i; eq.e; eq.iv; eq.c; 1];
A = zeros(N); v = n+3; c = n+4; x = n+5;
dF = zeros(1,N); dF([1 v x]) = F;                   % incidence
A(1,:) = -dF;             A(1,1) = A(1,1)-par.muh*eq.s;
A(2,:) =  dF;             A(2,2) = A(2,2)-par.nu*eq.i;
A(3,2) = eq.lamv*sv;      A(3,3:v) = -eq.lamv*D(3:v)';
A(3,3) = A(3,3)-(par.kap+par.muv)*eq.e(1);
for j = 2:n
    A(2+j,1+j) = par.kap*eq.e(j-1); A(2+j,2+j) = -(par.kap+par.muv)*eq.e(j);
end
A(v,v-1) = par.kap*eq.e(n); A(v,v) = -par.muv*eq.iv;
A(c,:) = par.K*dF/tauc;     A(c,c) = A(c,c)-eq.c/tauc;
A(x,c) = -eq.eta*eq.c/recov; A(x,x) = -1/recov;
A = A./repmat(D,1,N);
end

function m = maxre(par,eq,recov,tauc)
m = max(real(eig(jacobian_rel(par,eq,recov,tauc))));
end

function [err,l1] = lyapunov(par,eq,recov,tauc,w)
% First Lyapunov coefficient (Kuznetsov's formula) at a Hopf point
n = par.n; N = n+5; v = n+3; x = n+5; F = par.nu*eq.i;
A = jacobian_rel(par,eq,recov,tauc);
D = [eq.s; eq.i; eq.e; eq.iv; eq.c; 1];
g = zeros(N,1); g(1) = -1; g(2) = 1; g(n+4) = par.K/tauc; g = F*g./D;
S = @(u) -sum(u(3:v).*D(3:v));                      % perturbation of s_v
e1 = zeros(N,1); e1(3) = eq.lamv/eq.e(1);
B = @(u,y) g*(u(1)*y(v)+y(1)*u(v)+u(x)*(y(1)+y(v))+y(x)*(u(1)+u(v))+u(x)*y(x)) ...
    + e1*(u(2)*S(y)+y(2)*S(u));
C = @(u,y,t) g*(u(x)*y(x)*t(x) ...
    + u(x)*y(x)*(t(1)+t(v)) + u(x)*t(x)*(y(1)+y(v)) + y(x)*t(x)*(u(1)+u(v)) ...
    + u(x)*(y(1)*t(v)+t(1)*y(v)) + y(x)*(u(1)*t(v)+t(1)*u(v)) + t(x)*(u(1)*y(v)+y(1)*u(v)));
[V,L] = eig(A); L = diag(L); [err,k] = min(abs(L-1i*w)); err = err/w; q = V(:,k);
[U,M] = eig(A.'); M = diag(M); [~,k] = min(abs(M-1i*w)); p = conj(U(:,k));
p = p/conj(p'*q); I = eye(N); qb = conj(q);         % normalise <p,q> = 1
l1 = real(p'*C(q,q,qb) - 2*(p'*B(q,A\B(q,qb))) ...
    + p'*B(qb,(2i*w*I-A)\B(q,q)))/(2*w);
end

function [t,J] = simulate(par,eq,recov,tauc,years,keep)
% Integrate the nonlinear model (log variables for i, e_j, i_v); return last years
n = par.n;
y0 = [eq.s; log([1.05*eq.i; eq.e; eq.iv]); eq.c; -eq.E];
tk = 0:5:years*365;
opt = odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',20);
[~,Y] = ode15s(@(t,y) rhs(y,par,eq.eta,recov,tauc),tk,y0,opt);
k = tk >= (years-keep)*365;  Y = Y(k,:);  t = tk(k)'/365;
J = par.K*par.betah*exp(Y(:,n+5)+Y(:,n+3)).*Y(:,1);
end

function d = rhs(y,par,eta,recov,tauc)
n = par.n; s = y(1); i = exp(y(2)); e = exp(y(3:n+2)); iv = exp(y(n+3));
c = y(n+4); x = y(n+5); sv = 1-sum(e)-iv; f = par.betah*exp(x)*iv*s;
d = zeros(n+5,1);
d(1) = par.muh*(1-s)-f;
d(2) = f/i-par.nu;
d(3) = par.betav*i*sv/e(1)-(par.kap+par.muv);
for j = 2:n, d(2+j) = par.kap*e(j-1)/e(j)-(par.kap+par.muv); end
d(n+3) = par.kap*e(n)/iv-par.muv;
d(n+4) = (par.K*f-c)/tauc;
d(n+5) = -(x+eta*c)/recov;
end
