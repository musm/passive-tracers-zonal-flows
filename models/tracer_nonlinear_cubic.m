clear; close all;
rng(11); % For reproducibility

% ----------------------- Physical Parameters -----------------------
% System parameters
epsilon = 0.01;
Tmax = 1e6*epsilon;
nk = 1; % number of Fourier modes
k = 1:nk;

% Diffusion coefficients
d_T = 0.1;
kappa = 0.001;
d_v = 0.6;
nu = 0.1;

% Physical parameters
alpha = 1;
beta = 8.91;
F = 2.5;

% Zonal flow parameters
zonal_model = 'nonlinear_cubic';
a = 2;
f = 0;
c = 1;
b = 0;
A = 0;
B = 2.5;
sigma_U = sqrt(1);

% Define zonal flow functions
fU = @(u)  f + a*u + b*u^2 - c*u^3; 

% Calculate zonal flow PDF parameters
c1 = c*B^2;
b1 = 2*b*B^2 - 4*c*A*B;
a1 = 1 - (-3*A^2*c + a*B^2 + 2*A*b*B + c*sigma_U^2)/B^4;
d1 = (2*A^2*b*B-2*A^3*c + 2*A*a*B^2+2*B^3*f)/B^4;
d2 = (6*c*A - 2*b*B)/B^4;
dd = d1/sigma_U+ d2*sigma_U;

% Define zonal flow PDF
if A ~=0 || B ~= 0
    pi_U_raw = @(x) 1./((B*x-A).^2 + sigma_U^2).^a1 .* exp(dd*atan((B*x-A)/sigma_U)) .* exp((-c1*x.^2 + b1*x)/B.^4) ;
    pi_u =  @(x) pi_U_raw(x)/integral(@(u) pi_U_raw(u), -Inf, Inf);
else
    pi_U_raw = @(x) exp(2/sigma_U^2*(f*x + a/2*x.^2 + b/3*x.^3 - c/4*x.^4)) ;
    pi_u =  @(x) pi_U_raw(x)/integral(@(u) pi_U_raw(u), -Inf,Inf);  
end

% Shear flow parameters
shear_model = 'Rosby_Correlated';
shear_spectrum = 'equipartition';
E_v = ones(1,nk);

% Calculate shear flow coefficients
ak = k.*(F./k.^2 - 1);
bk = beta*k./(k.^2 + F);
gamma_v = d_v + nu*k.^2;
sigma_v = sqrt(2*gamma_v.*E_v);

% Tracer parameters
gamma_T = d_T + kappa*k.^2;

% Convenience variables
ck = -(ak + k);
dk = -bk;
% Estar = dk.^2/ck.^2;

% Time stepping
% delta = epsilon*0.05/min(min(b + ak*sigma_U/(sqrt(2*gamma_U))), min(-k*mean_u + k*sigma_U/(sqrt(2*gamma_U))));
delta = 0.07*epsilon;
n = floor(Tmax/delta) + 1;

% ----------------------- Initialization -----------------------
% Preallocate arrays
U = zeros(n,1);
v = zeros(n,nk);
T = zeros(n,nk);

% Create time vector
t = (0:n-1)*delta;

% Constants for integration
invsqrt2 = 1/sqrt(2);
sqrtdelta = sqrt(delta);

% ----------------------- Time Integration -----------------------
tic;
for i = 1:n-1
    % Update zonal flow
    U(i+1) = U(i) + fU(U(i))*delta + sigma_U*sqrt(delta)*randn() + (A - B*U(i))*sqrt(delta)*randn();
    
    % Calculate frequencies
    omega_v = ak*U(i) + bk;
    omega_T = -k*U(i);
    
    % Update v and T
    v(i+1,:) = exp(-gamma_v*delta + 1i*omega_v/epsilon*delta).*v(i,:) + sqrt(exp(-gamma_v*delta + 1i*omega_v/epsilon*delta))*sigma_v*sqrtdelta*invsqrt2*(randn() + 1i*randn());
    T(i+1,:) = exp(-gamma_T*delta/epsilon + 1i*omega_T/epsilon*delta).*T(i,:) - alpha/epsilon*v(i,:)*delta*exp(-gamma_T*delta/epsilon + 1i*omega_T/epsilon*delta);
end
toc;

% ----------------------- Plotting Setup -----------------------
% Create output directory and set save flag
figfolder = char(join(['figs/casenonlin_shear_', shear_model, '_', shear_spectrum, '_k', num2str(nk)], ''));
if ~isfolder(figfolder); mkdir(figfolder); end
if A == 0 && B == 0
    casename = sprintf('case-eps%.3f-a%.3f-f%.2f', epsilon, a, f);
else
    casename = sprintf('case-eps%.3f-a%.3f-f%.2f-A_%.2f-B_%.2f', epsilon, a, f, A, B);
end

fsave = 1;
mean_u = mean(U);
fprintf('mean_u = %.4f\n', mean_u)

omega_R = (-k-ak)*U - bk;
thres_u = -bk/(ak+k);
thres_w = 0;
fprintf('thres_u = %.4f\n', thres_u)
fprintf('thres_u - mean_u = %.4f\n', thres_u - mean_u)

xlims = 80;

% ----------------------- Plot 1: Real(T) and U -----------------------
figure; clf;
tl = tiledlayout(2,1,'TileSpacing','tight');

% Upper subplot: Real(T)
ax1 = nexttile;
plot(t, real(T));
set(gca,'fontsize',12)
ylabel('$\mathrm{Real}(\hat{T}_k)$', 'interpreter', 'latex', 'FontSize', 14);
title('Tracer','FontWeight','normal','FontSize', 14);
xlim([0 xlims])
ylims = ylim;
ylim(max(abs(ylims))*[-1, 1]);

% Lower subplot: U
ax2 = nexttile;
plot(t,U)
set(gca,'fontsize',12)
hold on;
yline(thres_u, '--')
title('Zonal Flow','FontWeight','normal','FontSize', 14);
ylabel('$u_t$', 'interpreter', 'latex', 'FontSize', 14);
xlabel('$t$', 'interpreter', 'latex', 'FontSize', 14);
xlim([0 xlims])

% Link axes and set figure properties
linkaxes([ax1,ax2], 'x');
set(gcf, 'Position', [560 528 660 330])
set(gcf,'color','w');

% Save figure
if fsave
    export_fig(sprintf('%s/%s-realization', figfolder, casename), '-q101','-p.01','-m4','-pdf','-png');
end

% ----------------------- Plot 2: Tracer PDF -----------------------
figure; clf;
set(gcf, 'Position', [1128 527 320 320])

% Calculate statistics
t_mean = mean(real(T));
t_var = var(real(T));
sparse_factor = 2;

% Calculate and plot empirical PDF
[p_T,px_T] = hpdf(real(T(1:sparse_factor:end)));
semilogy(px_T,p_T); hold on;
set(gca,'fontsize',12)

% Calculate and plot analytical PDF
pi_Tx = linspace(-20*sqrt(t_var),20*sqrt(t_var),512);
cond_var_T = @(u) alpha^2*E_v./(gamma_T^2 + (ck*u + dk).^2);
pi_T = zeros(length(pi_Tx),1);
for i = 1:length(pi_Tx)
    pi_T(i) = integral(@(u) (pi*cond_var_T(u)).^(-1/2).*exp(-pi_Tx(i).^2./cond_var_T(u)).*pi_u(u), -Inf, Inf);
end
plot(pi_Tx, pi_T, 'LineWidth', 1);


% Plot Gaussian fit
% px_u2_gauss = linspace(-4*sqrt(t_var) + t_mean, 4*sqrt(t_var) + t_mean, 250);
% plot(px_u2_gauss, normpdf(px_u2_gauss, t_mean, sqrt(t_var)), '--');

% Set plot properties
ylim([1e-5 1e1])
xlim([-10 10])
xlabel('$\mathrm{Real}(\hat{T}_k)$', 'interpreter', 'latex', 'FontSize', 14);
ylabel('PDF', 'FontSize', 14);
title('Tracer PDF', 'FontWeight','normal', 'FontSize', 14);

% Add legend
legend('Empirical','Analytical')
lgd = legend('Location', 'northwest', 'Box', 'off');
lgd.IconColumnWidth = 10;
lgd.LineWidth = 1;

set(gcf,'color','w');

% Save figure
if fsave
    export_fig(sprintf('%s/%s-tracerpdf', figfolder, casename), '-q101','-p.01','-m4','-pdf','-png');
end

% ----------------------- Plot 3: Conditional Variance -----------------------
figure; clf;
fplot(@(u) cond_var_T(u),[-10 1],'MeshDensity',500)
set(gca,'fontsize',12)
set(gcf,'Position',[1246 600 350 175])
xlabel('$u$', 'interpreter', 'latex', 'FontSize', 14);
title('Conditional Variance $\Sigma_k(u)$', 'interpreter', 'latex', 'FontSize', 14);
set(gcf,'color','w');

% Save figure
if fsave
    export_fig(sprintf('%s/%s-conditionalvariance', figfolder, casename), '-q101','-p.01','-m4','-pdf','-png');
end

% ----------------------- Plot 4: Zonal Flow PDF -----------------------
figure; clf;
set(gcf, 'Position', [1128 627 320 320])

% Calculate statistics
U_mean = mean(U);
U_var = var(U);
sparse_factor = 2;

% Calculate and plot empirical PDF
[p_U,px_U] = hpdf(U(1:sparse_factor:end));
semilogy(px_U,p_U); hold on;
set(gca,'fontsize',12)

% Plot analytical PDF
pi_Tx = linspace(-20*sqrt(U_var),20*sqrt(U_var),1024);
plot(pi_Tx, pi_u(pi_Tx), 'LineWidth', 1)


% % Plot Gaussian fit
% px_u2_gauss = linspace(-4*sqrt(U_var) + U_mean, 4*sqrt(U_var) + U_mean, 250);
% plot(px_u2_gauss, normpdf(px_u2_gauss, U_mean, sqrt(U_var)), '--');

% Set plot properties
ylim([1e-5 1e1])
xlim([-10 10])
xlabel('$u_t$', 'interpreter', 'latex', 'FontSize', 14);
ylabel('PDF', 'FontSize', 14);
title('Zonal Flow PDF', 'FontWeight','normal', 'FontSize', 14);

% Add legend
legend('Empirical','Analytical')
lgd = legend('Location', 'northwest', 'Box', 'off');
lgd.IconColumnWidth = 10;
lgd.LineWidth = 1;

set(gcf,'color','w');

% Save figure
if fsave
    export_fig(sprintf('%s/%s-zonalpdf', figfolder, casename), '-q101','-p.01','-m4','-pdf','-png');
end
 