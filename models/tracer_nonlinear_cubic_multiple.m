clear; close all;
% GUIDE
% Change spectraum to Kolmogorov or equipartition 
% case 1 in the paper and case 6 is with positive forcing if needed 

% ----------------------- Case Definitions -----------------------
% Define multiple cases with different parameters
casen{1}.f = 0;
casen{1}.a = -1;
casen{1}.b = 0;
casen{1}.c = 0;
casen{1}.sigma_U = 1;
casen{1}.B = 0;
casen{1}.name = 'linear';

casen{2}.f = 1.0;
casen{2}.a = -1;
casen{2}.b = 0;
casen{2}.c = 0;
casen{2}.sigma_U = 1;
casen{2}.B = 0;
casen{2}.name = 'linear';

% to match resonance!
casen{8}.f = 1.0183;
casen{8}.a = -1;
casen{8}.b = 0;
casen{8}.c = 0;
casen{8}.sigma_U = 1;
casen{8}.B = 0;
casen{8}.name = 'linear';


casen{3}.f = 0;
casen{3}.a = 2;
casen{3}.b = 0;
casen{3}.c = 1;
casen{3}.sigma_U = 1;
casen{3}.B = 0;
casen{3}.name = 'nonlin';

casen{4}.f = 0;
casen{4}.a = 2;
casen{4}.b = 0;
casen{4}.c = 1;
casen{4}.sigma_U = 1;
casen{4}.B = 2.5;
casen{4}.name = 'nonlin';

casen{5}.f = -1.0;
casen{5}.a = 2;
casen{5}.b = 0;
casen{5}.c = 1;
casen{5}.sigma_U = 1;
casen{5}.B = 2.5;
casen{5}.name = 'nonlin';

casen{6}.f = 1.0;
casen{6}.a = 2;
casen{6}.b = 0;
casen{6}.c = 1;
casen{6}.sigma_U = 1;
casen{6}.B = 2.5;
casen{6}.name = 'nonlin';

casen{7}.f = 1.0;
casen{7}.a = 2;
casen{7}.b = 0;
casen{7}.c = 1;
casen{7}.sigma_U = 1;
casen{7}.B = 0;
casen{7}.name = 'nonlin';

% Control parameters
fsave = 1;

% ----------------------- Main Loop Over Cases -----------------------
for cno = [8]
    disp(cno)
    shear_spectrum = ["equipartition"];
    
    for shear_model = ["random"]
        disp(shear_model)
        
        close all;
        
        % ----------------------- Physical Parameters -----------------------
        % System parameters
        epsilon = 0.01;
        Tmax = 1e6*epsilon;
        nk = 5;  % number of Fourier modes
        k = 1:nk;
        
        % Diffusion coefficients
        d_T = 0.1;
        kappa = 0.001;
        alpha = 1;
        gamma_T = d_T + kappa*k.^2; % damping
        
        
        % Zonal flow parameters
        f = casen{cno}.f;
        a = casen{cno}.a;
        b = casen{cno}.b;
        c = casen{cno}.c;
        A = 0;
        B = casen{cno}.B;
        sigma_U = casen{cno}.sigma_U;
        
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
            pi_u =  @(x) pi_U_raw(x)/integral(@(u) pi_U_raw(u), -Inf,Inf);
        else
            pi_U_raw = @(x) exp(2/sigma_U^2*(f*x + a/2*x.^2 + b/3*x.^3 - c/4*x.^4)) ;
            pi_u =  @(x) pi_U_raw(x)/integral(@(u) pi_U_raw(u), -Inf,Inf);  
        end
        
        % Determine model type
        if c == 0 && b == 0  
            zonal_model = 'linear';
        else
            zonal_model = 'nonlinear_cubic';
        end
        
        % ----------------------- Shear Flow Parameters -----------------------
        % Energy spectrum
        if strcmp(shear_spectrum, 'equipartition')
            E_v = ones(1,nk)/sum(ones(1,nk));
        elseif strcmp(shear_spectrum, 'Kolmogorov')
            E_v = k.^-5/3  /sum( k.^-5/3 );
        end
        
        % Damping parameters
        nu = 0.1;
        d_v = 0.6;
        gamma_v = d_v + nu*k.^2;
        sigma_v = sqrt(2*gamma_v.*E_v);
  
        % Model-specific parameters
        if strcmp(shear_model, 'Rosby')
            beta = 8.91;
            F = 16;
            ak = 0;
            bk = beta*k./(k.^2 + F);
        elseif strcmp(shear_model, 'Rosby_Correlated')
            beta = 8.91;
            F = 2.5;
            ak = k.*(F./k.^2 - 1);
            bk = beta*k./(k.^2 + F);
         elseif strcmp(shear_model, 'QG')
            beta = 8.91;
            F = 16;
            ak = k.*(F./k.^2 - 1);
            bk = beta*k./(k.^2 + F);
        elseif strcmp(shear_model, 'random')
            ak = 0;
            bk = 0;
        elseif strcmp(shear_model, 'non-dispersive')
            bk = 1.0183*k;  % MANUALLY MATCHED TO ROSBY_CORRELATED LOWEST MODE
            ak = 0;
        end
        
        % Convenience variables
        ck = -(ak + k);
        dk = -bk;
        Estar = dk.^2./ck.^2;
        
        % ----------------------- Time Integration Setup -----------------------
        delta = 0.07*epsilon;
        n = floor(Tmax/delta) + 1;
        
        % Initialize arrays
        U = zeros(n,1);
        v = zeros(n,nk);
        T = zeros(n,nk);
        t = (0:n-1)*delta;
        
        % Constants for integration
        invsqrt2 = 1/sqrt(2);
        sqrtdelta = sqrt(delta);
        
        % ----------------------- Time Integration -----------------------
        rng(11)
        for i = 1:n-1
            % Update zonal flow
            U(i+1) = U(i) + fU(U(i))*delta + sigma_U*sqrt(delta)*randn() + (A - B*U(i))*sqrt(delta)*randn();
            
            % Calculate frequencies
            omega_v = ak*U(i) + bk;
            omega_T = -k*U(i);
            
            % Update v and T
            v(i+1,:) = exp(-gamma_v*delta + 1i*omega_v/epsilon*delta).*v(i,:) + sqrt(exp(-gamma_v*delta + 1i*omega_v/epsilon*delta)).*sigma_v*sqrtdelta*invsqrt2*(randn() + 1i*randn());
            T(i+1,:) = exp(-gamma_T*delta/epsilon + 1i*omega_T/epsilon*delta).*T(i,:) - alpha/epsilon*v(i,:).*delta.*exp(-gamma_T*delta/epsilon + 1i*omega_T/epsilon*delta);
        end
        
        % ----------------------- Output Directory Setup -----------------------
        figfolder = sprintf('figs/case%s_shear_%s_%s_k%i',  casen{cno}.name, shear_model, shear_spectrum, nk);
        if ~isfolder(figfolder); mkdir(figfolder); end
        
        if A == 0 && B == 0
            casename = sprintf('case-eps%.3f-a%.2f-f%.2f', epsilon, a, f);
        else
            casename = sprintf('case-eps%.3f-a%.2f-f%.2f-A_%.2f-B_%.2f', epsilon, a, f, A, B);
        end
        
        % ----------------------- Plotting -----------------------
        nk_plot = 5;

        % Calculate thresholds and limits
        
        mean_u = mean(U);
        fprintf('mean_u = %.4f\n', mean_u)

        thres_u = -bk./(ak+k);
        thres_w = 0;
        xlims = 80;
        fprintf('thres_u = %.4f\n', thres_u)
        fprintf('thres_u - mean_u = %.4f\n', thres_u - mean_u)

        % ----------------------- Plot 1: Realization and Modes -----------------------
        f = figure;
        tiledlayout(2,1,'TileSpacing','tight');
        
        % Upper subplot: Real(T)
        ax1 = nexttile;
        plot(t, real(T(:,1:nk_plot)));
        set(gca,'fontsize',12)
        ylabel('$\mathrm{Real}(\hat{T}_k)$', 'interpreter', 'latex', 'FontSize', 14);
        xlim([0 xlims])
        ylims = ylim;
        ylim(max(abs(ylims))*[-1, 1]);
        a = gca;
        a.XTickLabel= ' '; % make the ticks blank
        title('Tracer Modes', 'FontWeight','normal', 'FontSize', 14);        

        % Lower subplot: U
        ax2 = nexttile;
        plot(t,U)
        set(gca,'fontsize',12)
        hold on;
        lg = zeros(nk_plot,1);
        for i = 1:nk_plot
            lg(i) = plot([0 t(end)], thres_u(i).*[1 1],'--');
        end
        ylabel('$u_t$', 'interpreter', 'latex', 'FontSize', 14);
        xlabel('$t$', 'interpreter', 'latex', 'FontSize', 14);
        title('Zonal Flow', 'FontWeight','normal', 'FontSize', 14);        
        xlim([0 xlims])
        
        % Link axes and set figure properties
        linkaxes([ax1,ax2], 'x');
        set(gcf, 'Position', [560 528 660 330])
        set(f,'color','w');
        
        % Add legend
        l = legend(lg, compose('$k = %d$', 1:nk_plot) );
        l.Orientation='horizontal';
        l.Position = [0.2623    0.5527    0.5058    0.0514];
        l.Box = "on";
        l.Interpreter = 'latex';

        if fsave
            export_fig(sprintf('%s/%s-realizationmodes', figfolder, casename), '-q101','-p.01','-m4','-pdf');
        end
        
        % ----------------------- Plot 2: Conditional Variance -----------------------
        f = figure;
        fplot(@(u) conditional_var_multiplemodes(u,alpha,E_v,gamma_T,ck,dk),[-10 1],'MeshDensity',500)
        set(gca,'fontsize',12)
        set(gcf,'Position',[1246 98 350 165])
        xlabel('$u$', 'interpreter', 'latex', 'FontSize', 14);
        title('Conditional Variance $\Sigma_k(u)$', 'interpreter', 'latex', 'FontSize', 14);
        set(f,'color','w');
        
        if fsave
            export_fig(sprintf('%s/%s-conditionalvariance', figfolder, casename), '-q101','-p.01','-m4','-pdf');
        end
        
        % ----------------------- Plot 3: Space-Time Plot -----------------------
        f = figure;
        sparsefactor = 10;
        tendp = 500;
        nendp = ceil(500/delta)+1;
        tsp = t(1:sparsefactor:nendp);
        x = linspace(0,2*pi,nk*2+1);
        TT = zeros(length(T(1:sparsefactor:nendp,1)),length(x));
        for j = 1:length(x)
            for ki = 1:nk
                TT(:,j) = TT(:,j) + 2*real(T(1:sparsefactor:nendp, ki).*exp(1i*ki*x(j)));
            end
        end
        pcolor(tsp,x,real(TT).');shading interp;
        ax = gca;
        set(gca,'layer','top')
        set(gca,'fontsize',12)
        colormap(redblue)
        colorbar; xlim([xlims-20 xlims])
        xlabel('$t$','interpreter','latex', 'FontSize', 14)
        ylabel('$x$','interpreter','latex', 'FontSize', 14)
        title('Tracer Field','FontWeight','normal','FontSize', 14);
        set(gcf, 'Position', [389 581 650 165]);
        clim([-4 4])
        set(f,'color','w');
        
        if fsave
            export_fig(sprintf('%s/%s-spacetime', figfolder, casename), '-q100','-p.01','-m4','-pdf','-png');
        end
        
        % ----------------------- Plot 4: Tracer Statistics -----------------------
        f = figure;
        tl = tiledlayout(1,3,'TileSpacing','tight');
        
        % First two subplots: Tt0
        ax1 = nexttile([1 2]);
        Tt0 = zeros(length(t),1);
        Tt0(:) = sum(2*real(T), 2);
        plot(t, Tt0);
        set(gca,'fontsize',12)
        maxTt0 = max(abs(Tt0(1:ceil(xlims/delta))));
        xlim([0 xlims])
        ylims = ylim;
        ylim(maxTt0*1.05*[-1, 1]);
        ylabel('$T_t(0)$', 'interpreter', 'latex', 'FontSize', 14)
        xlabel('$t$', 'interpreter', 'latex', 'FontSize', 14);
        title('Tracer', 'FontWeight','normal', 'FontSize', 14);

        % Third subplot: PDF
        ax2 = nexttile;
        mean_T = mean(TT(:));
        var_T = var(TT(:));
        px_u2_gauss = linspace(-4*sqrt(var_T) + mean_T, 4*sqrt(var_T) + mean_T, 250);
        
        pi_Tx = linspace(-20*sqrt(var_T),20*sqrt(var_T),512);
        pi_T = zeros(length(pi_Tx),1);
        for i = 1:length(pi_Tx)
            pi_T(i) = integral(@(u) normpdf(pi_Tx(i), 0 , sqrt(conditional_var_multiplemodes(u,alpha,E_v,gamma_T,ck,dk))).*pi_u(u), -Inf, Inf);
        end
        
        [p_T,px_T] = hpdf(TT(:));
        semilogy(px_T,p_T); hold on;
        semilogy(pi_Tx, pi_T, 'LineWidth', 1);
        % semilogy(px_u2_gauss, normpdf(px_u2_gauss, mean_T, sqrt(var_T)), '--');
        set(gca,'fontsize',12)
        ylim([5e-6 2e1])
        xlimpdf = 20;
        xlim(xlimpdf*[-1 1])
        xlabel('$\mathrm{Real}(\hat{T}_k)$', 'interpreter', 'latex', 'FontSize', 14);
        ylabel('PDF', 'FontSize', 14);
        title('Tracer PDF', 'FontWeight','normal', 'FontSize', 14);

        % Add legend
        legend('Empirical','Analytical')
        lgd = legend('Location', 'northwest', 'Box', 'off');
        lgd.IconColumnWidth = 10;
        lgd.LineWidth = 1;
        lgd.Position = [0.7009 0.7125 0.1023 0.1525];
        
        % Set figure properties
        set(gcf, 'Position', [262 433 660 200]);
        set(f,'color','w');
        
        if fsave
            export_fig(sprintf('%s/%s-realizationTx0PDF', figfolder, casename), '-q101','-p.01','-m4','-pdf');
        end
        
        % ----------------------- Plot 5: Zonal Flow PDF -----------------------
        f = figure;
        set(gcf, 'Position', [1128 627 200 200])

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

        set(f,'color','w');

        % Save figure
        if fsave
            export_fig(sprintf('%s/%s-zonalpdf', figfolder, casename), '-q101','-p.01','-m4','-pdf');
        end
        
    end
end
