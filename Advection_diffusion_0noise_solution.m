% Advection_diffusion_0noise_solution.m
% Solution generation for advection-diffusion equation with periodic boundary conditions
% This script generates the synthetic solution data for weak varying coefficient identification

%% B-spline Setup
numbofknots = 7;  % Number of knots for B-spline basis
numbofpoints = 200; % Number of spatial points

% Domain boundaries
boundary_left = 0;
boundary_right = 2;

% Create spatial grid
knots = linspace(boundary_left, boundary_right, numbofknots+1);
deltaz = knots(2)-knots(1); % knot spacing
M = length(knots);
k = 6;  % B-spline degree

% Extend knots for periodic boundary conditions
extendknots = extendedknots(knots,k);
allknot = [extendknots knots];

% Create B-spline basis matrix
matrixa = bsplinebasis_knotsmatrix(k, numbofknots, allknot);

%% Spatial Grid Construction
x_points = linspace(boundary_left, boundary_right, numbofpoints+1);
x_spacing = x_points(2) - x_points(1);
extended_x_points = (round((allknot(1)-(boundary_left)) / x_spacing) : -1) * x_spacing + (boundary_left);
all_x_points = [extended_x_points x_points];

% Construct B-spline basis functions
B_spline_matrix = zeros(size(all_x_points,2),size(matrixa,2));
for i = 1:size(matrixa,2)
    knots_vec = matrixa(:,i)';
    b2 = spmak(knots_vec,1);
    B_spline_matrix(:,i) = fnval(b2,all_x_points)';
end

% Apply periodic boundary conditions
B_spline_matrix(end-find(all_x_points==boundary_left)+1:end,:) = B_spline_matrix(1:find(all_x_points==boundary_left),:) + B_spline_matrix(end-find(all_x_points==boundary_left)+1:end,:);
B_spline_matrix_periodic = B_spline_matrix(find(all_x_points==boundary_left):end,:);

%% Construct Derivative Matrices
% 1st derivative
B_spline_1stder = zeros(size(all_x_points,2),size(matrixa,2));
for i = 1:size(matrixa,2)
    knots_vec = matrixa(:,i)';
    b2 = spmak(knots_vec,1);
    db1 = fnder(b2);
    B_spline_1stder(:,i) = [fnval(db1,all_x_points)];
end
B_spline_1stder(end-find(all_x_points==boundary_left)+1:end,:) = B_spline_1stder(1:find(all_x_points==boundary_left),:) + B_spline_1stder(end-find(all_x_points==boundary_left)+1:end,:);
B_spline_1stder_periodic = B_spline_1stder(find(all_x_points==boundary_left):end,:);

% 2nd derivative
B_spline_2ndder = zeros(size(all_x_points,2),size(matrixa,2));
for i = 1:size(matrixa,2)
    knots_vec = matrixa(:,i)';
    b2 = spmak(knots_vec,1);
    db2 = fnder(b2,2);
    B_spline_2ndder(:,i) = [fnval(db2,all_x_points)];
end
B_spline_2ndder(end-find(all_x_points==boundary_left)+1:end,:) = B_spline_2ndder(1:find(all_x_points==boundary_left),:) + B_spline_2ndder(end-find(all_x_points==boundary_left)+1:end,:);
B_spline_2ndder_periodic = B_spline_2ndder(find(all_x_points==boundary_left):end,:);

% 3rd derivative
B_spline_3rdder = zeros(size(all_x_points,2),size(matrixa,2));
for i = 1:size(matrixa,2)
    knots_vec = matrixa(:,i)';
    b2 = spmak(knots_vec,1);
    db3 = fnder(b2,3);
    B_spline_3rdder(:,i) = [fnval(db3,all_x_points)];
end
B_spline_3rdder(end-find(all_x_points==boundary_left)+1:end,:) = B_spline_3rdder(1:find(all_x_points==boundary_left),:) + B_spline_3rdder(end-find(all_x_points==boundary_left)+1:end,:);
B_spline_3rdder_periodic = B_spline_3rdder(find(all_x_points==boundary_left):end,:);

% 4th derivative
B_spline_4thder = zeros(size(all_x_points,2),size(matrixa,2));
for i = 1:size(matrixa,2)
    knots_vec = matrixa(:,i)';
    b2 = spmak(knots_vec,1);
    db4 = fnder(b2,4);
    B_spline_4thder(:,i) = [fnval(db4,all_x_points)];
end
B_spline_4thder(end-find(all_x_points==boundary_left)+1:end,:) = B_spline_4thder(1:find(all_x_points==boundary_left),:) + B_spline_4thder(end-find(all_x_points==boundary_left)+1:end,:);
B_spline_4thder_periodic = B_spline_4thder(find(all_x_points==boundary_left):end,:);

%% PDE Parameters
N = numbofpoints;
deltax = 1/100;
xmesh = boundary_left:deltax:boundary_right;
xnew = xmesh';
LenX = length(xmesh);

deltat = 5e-5;
T = 0.05;
tmesh = 0:deltat:T;
LenT = length(tmesh);

tgrid = tmesh;
deltatgrid = tgrid(2)-tgrid(1);

% Coefficients
ax = 0.2*ones(1,N+1);     % constant diffusion coefficient
cuux = 3*(sin(2*xmesh*pi)+3);      % varying advection coefficient

% Initial condition
f = @(x) (sin(4*pi*x)).^2.*cos(2*pi*x)+sin(6*pi*x);
u0 = f(xmesh);

%% Solve PDE
u = zeros(LenT,N+1);
u(1,:) = u0;

for itert = 2 : LenT
    % Periodic boundary handling for first point
    for iterx = 1
        diff = ax(iterx)*(u(itert-1,iterx+1)-2*u(itert-1,iterx)+u(itert-1,N))/deltax^2;
        u(itert,iterx) = u(itert-1,iterx) + deltat*( - cuux(iterx)*(u(itert-1,iterx+1)-u(itert-1,N))/(2*deltax) + diff);
    end

    % Interior points
    for iterx = 2 : N
        diff = ax(iterx)*(u(itert-1,iterx+1)-2*u(itert-1,iterx)+u(itert-1,iterx-1))/deltax^2;
        u(itert,iterx) = u(itert-1,iterx) + deltat*( - cuux(iterx)*(u(itert-1,iterx+1)-u(itert-1,iterx-1))/(2*deltax) + diff);
    end

    % Periodic boundary handling for last point
    for iterx = N+1
        diff = ax(iterx)*(u(itert-1,2)-2*u(itert-1,iterx)+u(itert-1,iterx-1))/deltax^2;
        u(itert,iterx) = u(itert-1,iterx) + deltat*( - cuux(iterx)*(u(itert-1,2)-u(itert-1,iterx-1))/(2*deltax) + diff);
    end
end

%% Add Noise (currently set to 0)
noise = 0;
Datau = u;
sigma = (noise/100)*norm(Datau-(max(Datau(:))+min(Datau(:)))/2,'fro')/sqrt(LenT*LenX);
Datau_noisy = Datau + normrnd(0,sigma,LenT,LenX);
u = Datau_noisy;






%% Save Solution Data
save('Advection_diffusion_0noise_solution.mat', ...
    'u', ...           % Solution matrix
    'xmesh', ...       % Spatial grid 
    'xnew', ...       
    'tmesh', ...       % Temporal grid
    'T', ...       % T
    'deltatgrid', ...       % 
    'Datau_noisy', ... % Noisy solution (currently noise=0)
    'boundary_left', ... % Domain boundaries
    'boundary_right', ...
    'numbofknots', ... % B-spline parameters
    'k', ...           % B-spline degree
    'numbofpoints', ... % Spatial resolution
    'deltax', ...      % Spatial step
    'deltat', ...      % Temporal step
    'ax', ...          % Exact diffusion coefficient
    'cuux', ...        % Exact advection coefficient
    'B_spline_matrix_periodic', ... % B-spline basis matrix
    'B_spline_1stder_periodic', ... % 1st derivative matrix
    'B_spline_2ndder_periodic', ... % 2nd derivative matrix
    'B_spline_3rdder_periodic', ... % 3rd derivative matrix
    'B_spline_4thder_periodic', ... % 4th derivative matrix
    'LenX', ...        % Number of spatial points
    'LenT', ...        % Number of time steps
    'N');               % Number of spatial intervals

fprintf('Solution data saved to Advection_diffusion_0noise_solution.mat\n');
fprintf('Grid size: %d spatial points × %d time steps\n', LenX, LenT);
fprintf('Spatial domain: [%.1f, %.1f]\n', boundary_left, boundary_right);
fprintf('Time domain: [0, %.3f]\n', T);