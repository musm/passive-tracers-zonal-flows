% Specify folder for saving
folder = 'figs';
if ~exist(folder, 'dir')
    mkdir(folder);
end

%% visualization of the discriminant in 3D of the cubic nonlinear zonal model

c = 1.0;

% c2 is -b/c
% c1 is -a/c
% c0 is -f/c

% Define the range for a, b, and f
a = linspace(-5, 5, 400);
b = linspace(-5, 5, 400);
f = linspace(-5, 5, 400);

% Create a 3D grid
[x, y, z] = meshgrid(a, b, f);
Delta = y.^2 .* x.^2 + 4*x.^3 - 4*y.^3.*z - 18*y.*x.*z - 27*z.^2;

% Visualize the isosurface where Delta = 0
fig = figure('Color', 'white'); clf;
fig.Position(3:4) = [425 355]; % Set only width and height

% Create isosurface with positive threshold and smooth it
p = patch(isosurface(x, y, z, Delta, 0.0001)); % Use positive threshold
isonormals(x, y, z, Delta, p);

% Apply smoothing to the surface
% Reduce patch complexity while maintaining shape
reducepatch(p, 0.5);  % Simplify the surface to 50% complexity

% Set material properties for better rendering
p.FaceColor = 'interp';
p.EdgeColor = 'none';
p.FaceAlpha = 0.9; % Adjust transparency
material('dull');   % Use dull material for better rendering

% Compute and color the surface using the gradient
[gx, gy, gz] = gradient(Delta, a(2)-a(1), b(2)-b(1), f(2)-f(1));
gradient_magnitude = sqrt(gx.^2 + gy.^2 + gz.^2);
colorData = log(1 + 0.05 * gradient_magnitude); % Logarithmic scaling
isocolors(x, y, z, colorData, p); % Map colors based on gradient magnitude

% Label the axes with LaTeX formatting
xlabel('$a$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$b$', 'Interpreter', 'latex', 'FontSize', 14);
zlabel('$f$', 'Interpreter', 'latex', 'FontSize', 14);
title('$\Delta = 0$', 'Interpreter', 'latex', 'FontSize', 16);

% Plot the triple root line: a = -b^2 / 3
b_vals = linspace(-4, 4, 200); % Range for b
a_vals = -b_vals.^2 / 3; % Solve for a
f_vals = - a_vals.*b_vals/(3*c) - (2*b_vals.^3)/(27*c^2);

% Plot the triple root line
hold on;
plot3(a_vals, b_vals, f_vals, 'Color', [0.8941 0.1020 0.1098], 'LineWidth', 3, 'DisplayName', 'Triple Root Line');

% Improve the appearance of the plot
grid on;
axis equal;
colormap(crameri("batlow")); % Use a visually pleasing colormap

% Set camera and lighting
campos([-65 -45 50]); % Set camera position
lighting gouraud;

% Export the plot as a high-quality image
filename = fullfile(folder, 'discriminant_delta_3d.png');
exportgraphics(gcf, filename, 'Resolution', 300);


%% visualization of the discriminant in 2D of the cubic nonlinear zonal model

c = 1; % Fixed value of c
b = 0; % Fixed value of b


% Define parameters
color = crameri('batlow',10); % Use a color palette
color1 = color(5,:);
color2 = color(3,:);

% Define the boundary equations
fbp = @(a) - a*b/(3*c) - (2*b^3)/(27*c^2) + 2*c*(a./(3*c) + b^2/(9*c^2)).^(3/2);
fbm = @(a) - a*b/(3*c) - (2*b^3)/(27*c^2) - 2*c*(a./(3*c) + b^2/(9*c^2)).^(3/2);

% Compute the critical point
ac = -b^2/(3*c);

% Create figure and plot
fig2 = figure('Color', 'white');
fig2.Position(3:4) = [425 355]; % Set only width and height
hold on; box on;

% Define the range for shading
a_vals = linspace(-2, 5, 250);
f_upper = real(fbp(a_vals)); % Upper boundary
f_lower = real(fbm(a_vals)); % Lower boundary

% Fill regions
fill([a_vals, fliplr(a_vals)], [f_upper, fliplr(ones(size(a_vals))*15)], color1,'FaceAlpha', 0.2, 'EdgeColor', 'none'); % Upper region (1 real root)
fill([a_vals, fliplr(a_vals)], [f_lower, fliplr(-ones(size(a_vals))*15)], color1, 'FaceAlpha', 0.2, 'EdgeColor', 'none'); % Lower region (1 real root)
fill([a_vals, fliplr(a_vals)], [f_upper, fliplr(f_lower)], color2, 'FaceAlpha', 0.2, 'EdgeColor', 'none'); % Middle region (3 real roots)

% Plot the boundaries
fplot(@(x) fbp(x), [-b^2/(3*c) 5], 'linewidth', 2, 'color', color2);
fplot(@(x) fbm(x), [-b^2/(3*c) 5], 'linewidth', 2, 'color', color2);

% Add vertical dashed line for critical point
xline(ac, 'k--', 'LineWidth', 2, 'Alpha', 0.5);
plot(ac,- ac.*b/(3*c)-(2*b^3)/(27*c^2), '.', 'MarkerSize', 20, 'Color', color2);

% Add text labels
text(0.5, 3, {'1 stable equilibrium'}, 'FontSize', 14);
text(2, 0, {'2 stable equilibria', '1 unstable equilibrium'}, 'FontSize', 14);

% Label axes
xlabel('$a$', 'interpreter', 'latex', 'FontSize', 14);
ylabel('$f$', 'interpreter', 'latex', 'FontSize', 14);
xlim([-2 5]);
ylim([-5 5]);

% Title and grid
title('$b = 0$', 'Interpreter', 'latex', 'FontSize', 16);

filename = fullfile(folder, sprintf('discriminant_delta_2D-b=%.2f.pdf',b));
exportgraphics(gcf, filename, 'Resolution', 300);
