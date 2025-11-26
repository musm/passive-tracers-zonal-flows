% Define parameter cases
cases = struct();

% Linear case with additive noise only (B=0)
cases.linear_additive = struct(...
    'f', 0, ...
    'a', -1, ...
    'c', 0, ...
    'b', 0, ...
    'A', 0, ...
    'B', 0, ...    % No multiplicative noise
    'sigma_u', 1, ... % Noise intensity
    'name', 'linear_additive' ...
);

% Nonlinear case with both additive and multiplicative noise (B≠0)
cases.nonlinear_both_noises = struct(...
    'f', 1, ...
    'a', 2, ...
    'c', 1, ...
    'b', 0, ...
    'A', 0, ...
    'B', 2.5, ...  % Multiplicative noise present
    'sigma_u', 1, ... % Noise intensity
    'name', 'nonlinear_both_noises' ...
);

% Nonlinear case with additive noise only (B=0)
cases.nonlinear_additive = struct(...
    'f', 1, ...
    'a', 2, ...
    'c', 1, ...
    'b', 0, ...
    'A', 0, ...
    'B', 0, ...    % No multiplicative noise
    'sigma_u', 1, ... % Noise intensity
    'name', 'nonlinear_additive' ...
);

% Nonlinear case with zero forcing but both noise types
cases.nonlinear_zero_forcing = struct(...
    'f', 0, ...
    'a', 2, ...
    'c', 1, ...
    'b', 0, ...
    'A', 0, ...
    'B', 2.5, ...  % Multiplicative noise present
    'sigma_u', 1, ... % Noise intensity
    'name', 'nonlinear_zero_forcing' ...
);

%%% INPUT

% Select which case to run (change this to run different cases)
current_case = cases.nonlinear_zero_forcing;

% Specify folder for saving
folder = 'figs';
if ~exist(folder, 'dir')
    mkdir(folder);
end

%%   
rng(2920)  % Set random seed for reproducibility

% Extract parameters from selected case
f = current_case.f;
a = current_case.a;
c = current_case.c;
b = current_case.b;
A = current_case.A;
B = current_case.B;
sigma_u = current_case.sigma_u;

% Model
fu = @(u) f + a*u + b*u^2 - c*u^3; 
potential = @(x) -(f*x + a/2*x.^2 + b/3*x.^3 - c/4*x.^4);

% %%--- Analytical PDF ---%%

% Derived constants for analytical PDF
c1 = c*B^2;
b1 = 2*b*B^2 - 4*c*A*B;
a1 = 1 - (-3*A^2*c + a*B^2 + 2*A*b*B + c*sigma_u^2)/B^4;
d1 = (2*A^2*b*B-2*A^3*c + 2*A*a*B^2+2*B^3*f)/B^4;
d2 = (6*c*A - 2*b*B)/B^4;
d = d1/sigma_u+ d2*sigma_u;

% Analytical PDF definition
if A ~=0 || B ~= 0
    pi_u_raw = @(x) 1./((B*x-A).^2 + sigma_u^2).^a1 .* exp(d*atan((B*x-A)/sigma_u)) .* exp((-c1*x.^2 + b1*x)/B.^4) ;
else
    pi_u_raw = @(x) exp(2/sigma_u^2 * (f*x + a/2*x.^2 + b/3*x.^3 - c/4*x.^4));
end
norm_factor = integral(@(x) pi_u_raw(x), -Inf, Inf);
pi_u = @(x) pi_u_raw(x) / norm_factor;

% %%--- Simulation ---%%

% Time-stepping parameters
epsilon = 0.01;
Tmax = 1e4;
delta = 0.08*epsilon;
n = floor(Tmax/delta) + 1;
u = zeros(n,1);
t = linspace(0, Tmax, n);

% Numerical simulation (Euler-Maruyama method)
for i = 1:n-1
    u(i+1) = u(i)  + fu(u(i))*delta +  sigma_u*sqrt(delta)*randn() + (A - B*u(i))*sqrt(delta)*randn();
end

% %%--- Plotting ---%%

fg = figure(1); clf;
fg.Position = [281 716 900 165];
tl = tiledlayout(1,5,'TileSpacing','tight');

% time series of u(t)
ax1 = nexttile(tl, [1,3]);
plot(t,u);
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$u(t)$', 'Interpreter', 'latex', 'FontSize', 14);
title('Zonal Flow', 'FontWeight','normal', 'FontSize', 14);      
xlim([0 100])

% Empirical vs Analytical PDF
ax2 = nexttile();
sparse_factor = 1;
u_var = var(u);
ux = linspace(-20*sqrt(u_var), 20*sqrt(u_var), 2^12);
[p_u,p_ux] = hpdf(u(1:sparse_factor:end), ux);
semilogy(p_ux, p_u, 'DisplayName', 'Empirical');
hold on;
semilogy(ux, pi_u(ux), 'DisplayName', 'Analytical', 'LineWidth', 1);
xlabel('$u$', 'Interpreter', 'latex', 'FontSize', 14);
title('Zonal PDF', 'FontWeight','normal', 'FontSize', 14);
lgd = legend('Location', 'northwest', 'Box', 'off', 'FontSize', 8);
lgd.IconColumnWidth = 10;
% lgd.Position = [0.6075 0.7166 0.0709 0.1578];
lgd.LineWidth = 1;
xlim([-10 10]);
ylim([1e-6 1e2]);

% Potential
if c ~= 0 % assume linear
    ax3 = nexttile();
    fplot(@(x) potential(x),[-5 5]);
    ylim([-5 15]);
    title('Potential', 'FontWeight','normal', 'FontSize', 12);
    xlabel('$u$', 'Interpreter', 'latex', 'FontSize', 14);
end

% % Title based on case
% if c ~= 0 % nonlinear case
%     title(tl, sprintf('$a=%.0f, f=%.1f$', a, f),'Interpreter', 'latex', 'FontWeight','normal', 'FontSize', 14);
% else
%     title(tl, ' ','Interpreter', 'latex', 'FontWeight','normal', 'FontSize', 14); % add blank to make it consistent heigh as in the other case
% end

% Generate filename based on case parameters
if A ~=0 || B ~= 0
    fname = sprintf('zonal_regime_a=%.2f-f=%.2f-c=%.2f-b=%.2f-A=%.2f-B=%.2f',a,f,c,b,A,B);
elseif c == 0
    fname = sprintf('zonal_regime_a=%.2f-f=%.2f',a,f);
else
    fname = sprintf('zonal_regime_a=%.2f-f=%.2f-c=%.2f-b=%.2f',a,f,c,b);
end
filename = fullfile(folder, [fname, '.pdf']);

% Export figure
set(gcf,'color','w');
export_fig(filename, '-q101','-p.01','-m4','-pdf');