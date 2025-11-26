clear; close all;
rng(10); % For reproducibility

% ----------------------- Output Directory Setup -----------------------
figfolder = 'figs/linear-onemode-qg';

% ----------------------- Physical Parameters -----------------------
% System parameters
epsilon = 0.001;
Tmax = 1e6*epsilon;
k = 1;  % wave number

% Diffusion coefficients
d_T = 0.1;
kappa = 0.001;
d_v = 0.6;
nu = 0.1;

% Physical parameters
alpha = 1;
beta = 8.91;
F = 2.5;

% Energy parameters
E_u = 0.5;
E_v = 1;

% Flow parameters
gamma_U = 1.0;
sigma_U = sqrt(2*gamma_U.*E_u);
f_U = 0.4431;

fU = @(U) -gamma_U*U;
fsigma_U = @(U) sigma_U;


mean_u = f_U/gamma_U;

% aside
% (-b )/(a +k)- uthreshold
%

% Calculate shear flow coefficients
% a = 0;
% b = 0;
ak = k.*(F./k.^2 - 1);
bk = beta*k./(k.^2 + F);
gamma_v = d_v + nu*k.^2;
sigma_v = sqrt(2*gamma_v.*E_v);

% Tracer parameters
gamma_T = d_T + kappa*k.^2;

% Convenience variables
c = -(ak+k); % conviencne
d = -bk; % conviencne
% Estar = d^2/c^2;

% Time stepping
% delta = epsilon*0.05/min(min(b + a*sigma_U/(sqrt(2*gamma_U))), min(-k*mean_u + k*sigma_U/(sqrt(2*gamma_U))));
delta = 0.07*epsilon;
n = floor(Tmax/delta) + 1;

% ----------------------- Initialization -----------------------
% Preallocate arrays
U = zeros(n,1);
v = zeros(n,1);
T = zeros(n,1);

% Create time vector
t = (0:n-1)*delta;

% Constants for integration
invsqrt2 = 1/sqrt(2);
sqrtdelta = sqrt(delta);

% ----------------------- Time Integration -----------------------
tic;
for i = 1:n-1
    % Update zonal flow
    U(i+1) = U(i) + (-gamma_U*U(i) + f_U)*delta + sigma_U*sqrt(delta)*randn();
    
    % Calculate frequencies
    omega_v = ak*U(i) + bk;
    omega_T = -k*U(i);
    
    % Update v and T
    v(i+1,:) = exp(-gamma_v*delta + 1i*omega_v/epsilon*delta).*v(i,:) + sqrt(exp(-gamma_v*delta + 1i*omega_v/epsilon*delta))*sigma_v*sqrtdelta*invsqrt2*(randn() + 1i*randn());
    T(i+1,:) = exp(-gamma_T*delta/epsilon + 1i*omega_T/epsilon*delta).*T(i,:) - alpha/epsilon*v(i,:)*delta*exp(-gamma_T*delta/epsilon + 1i*omega_T/epsilon*delta);
end
toc;

%% ----------------------- Plotting Setup -----------------------
% Create output directory and set save flag
if ~isfolder(figfolder); mkdir(figfolder); end
fsave = 1;

% Calculate quantities for plotting
omega_R = (-k-ak)*U - bk;
thres_u = -bk/(ak+k);
thres_w = 0;
fprintf('thres_u = %.4f\n', thres_u)
fprintf('thres_u - mean_u = %.4f\n', thres_u - mean_u)

xlims = 80;

% ----------------------- Plot 1: Real(T) and omega_R -----------------------
f = figure;
tl = tiledlayout(2,1,'TileSpacing','tight');
% title(tl, sprintf('\\epsilon = %.3f', epsilon))

% Upper subplot: Real(T)
ax1 = nexttile;
plot(t, real(T));
set(gca,'fontsize',12)
ylabel('$\mathrm{Real}(\hat{T}_k)$', 'interpreter', 'latex', 'FontSize', 14);
xlim([0 xlims])
ylim([-15, 15]);

% Lower subplot: omega_R
ax2 = nexttile;
plot(t,omega_R)
set(gca,'fontsize',12)
hold on;
yline(thres_w, '--')
ylabel('$\omega_R$', 'interpreter', 'latex', 'FontSize', 14);
xlabel('$t$', 'interpreter', 'latex', 'FontSize', 14);
xlim([0 xlims])

% Link axes and set figure properties
linkaxes([ax1, ax2], 'x');
set(gcf, 'Position', [560 528 660 330])
set(f,'color','w');

% Save figure
if fsave
    export_fig(sprintf('%s/single-mode-w-eps%.3f-real', figfolder, epsilon),'-q101','-p.01','-m4','-pdf');
end

% ----------------------- Plot 2: Real(T) and U -----------------------
f = figure;
tl = tiledlayout(2,1,'TileSpacing','tight');
% title(tl, sprintf('\\epsilon = %.3f', epsilon),'FontSize', 14);

% Upper subplot: Real(T)
ax1 = nexttile;
plot(t, real(T));
set(gca,'fontsize',12)
ylabel('$\mathrm{Real}(\hat{T}_k)$', 'interpreter', 'latex', 'FontSize', 14);
title('Tracer','FontWeight','normal','FontSize', 14);
xlim([0 xlims])
ylim([-15, 15]);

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
ylim([-4, 4]);

% Link axes and set figure properties
linkaxes([ax1,ax2], 'x');
set(gcf, 'Position', [560 528 660 330])
set(gcf,'color','w');

% Save figure
if fsave
    export_fig(sprintf('%s/single-mode-u-eps%.3f-real', figfolder, epsilon),'-q101','-p.01','-m4','-pdf');
end

% ----------------------- Plot 3: PDFs -----------------------
figure;  

% Calculate statistics
t_mean = mean(real(T));
t_var = var(real(T));
sparse_factor = 2;

% Calculate and plot empirical PDF
[p_T,px_T] = hpdf(real(T(1:sparse_factor:end)));
semilogy(px_T,p_T); hold on;
% px_u2_gauss = linspace(-4*sqrt(t_var) + t_mean, 4*sqrt(t_var) + t_mean, 250);
set(gca,'fontsize',12)

% Calculate and plot analytical PDF
pi_Tx = linspace(-20*sqrt(t_var),20*sqrt(t_var),512);
cond_var_T = @(u) alpha^2*E_v./(gamma_T^2 + ((-k - ak)*u - bk).^2);
pi_u = @(u) normpdf(u, f_U/gamma_U, sigma_U/sqrt(2*gamma_U));
pi_T = zeros(length(pi_Tx),1);
for i = 1:length(pi_Tx)
    pi_T(i) = integral(@(u) (pi*cond_var_T(u)).^(-1/2).*exp(-pi_Tx(i).^2./cond_var_T(u)).*pi_u(u), -Inf, Inf);
end
plot(pi_Tx, pi_T, 'LineWidth', 1)
% plot(px_u2_gauss, normpdf(px_u2_gauss, t_mean, sqrt(t_var)), '--');
ylim([1e-5 1e1])
xlim([-15 15])
xlabel('$\mathrm{Real}(\hat{T}_k)$', 'interpreter', 'latex', 'FontSize', 14);
ylabel('PDF', 'FontSize', 14);
title('Tracer PDF', 'FontWeight','normal', 'FontSize', 14);

% Add legend
legend('Empirical','Analytical')
lgd = legend('Location', 'northwest', 'Box', 'off');
lgd.IconColumnWidth = 10;
lgd.LineWidth = 1;

% Set figure properties
set(gcf, 'Position', [1128 527 320 320])
set(gcf,'color','w');

% Save figure
if fsave
    export_fig(sprintf('%s/single-mode-eps%.3f-pdf', figfolder, epsilon),'-q101','-p.01','-m4','-pdf');
end

% ----------------------- Plot 4: Conditional Variance -----------------------
figure;
fplot(@(u) cond_var_T(u),[-10 1],'MeshDensity',500)
set(gca,'fontsize',12)
set(gcf,'Position',[1246 98 459 172])
xlabel('$u$', 'interpreter', 'latex', 'FontSize', 14);
title('conditional variance', 'FontWeight','normal', 'FontSize', 14);
set(gcf,'color','w');

% Save figure
if fsave
    export_fig(sprintf('%s/cond-var-eps%.3f', figfolder, epsilon),'-q101','-p.01','-m4','-pdf');
end



