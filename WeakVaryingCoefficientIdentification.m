function results = WeakVaryingCoefficientIdentification(u, xnew, xmesh, T, tmesh, deltatgrid, varargin)
% WeakVaryingCoefficientIdentification
% Identifies spatially varying coefficients in advection-diffusion equations
% using weak formulation and group sparsity methods
%
% Input:
%   u - Solution matrix (LenT × N)
%   xmesh - Spatial grid vector
%   tmesh - Temporal grid vector
%   varargin - Optional parameters structure
%
% Output:
%   results - Structure containing identification results
%
% Optional parameters (via varargin):
%   .numbofknots - Number of B-spline knots (default: 7)
%   .k - B-spline degree (default: 6)
%   .tauhat - Test function parameter (default: sqrt(6)/(2*sqrt(k)/(k+1)))
%   .tauhat_t - Temporal test function parameter (default: 0.6)
%   .rho - RR criterion parameter (default: 0.01)
%   .Tau - Trimming threshold (default: 0.1)
%   .display_tex - Display progress (default: 0)

%% Parse Input Parameters
% Set default parameters
params.numbofknots = 7;
params.k = 6;
params.rho = 0.01;
params.Tau = 0.1;
params.display_tex = 0;

% Parse optional parameters
if nargin > 3
    inputParams = varargin{1};
    fnames = fieldnames(inputParams);
    for i = 1:length(fnames)
        params.(fnames{i}) = inputParams.(fnames{i});
    end
end

%% Initialize Results Structure
results = struct();
results.u = u;
results.xmesh = xmesh;
results.tmesh = tmesh;

%% Domain Parameters
boundary_left = min(xmesh);
boundary_right = max(xmesh);
numbofpoints = length(xmesh) - 1;
deltax = xmesh(2) - xmesh(1);
deltat = tmesh(2) - tmesh(1);
LenT = length(tmesh);
LenX = length(xmesh);

% Set default tauhat if not provided
if ~isfield(params, 'tauhat')
    params.tauhat = sqrt(6)/(2*sqrt(params.k)/(params.k+1));
end
if ~isfield(params, 'tauhat_t')
    params.tauhat_t = 0.6;
end

%% B-spline Basis Construction
% Create knots
knots = linspace(boundary_left, boundary_right, params.numbofknots+1);
deltaz = knots(2)-knots(1);
extendknots = extendedknots(knots,params.k);
allknot = [extendknots knots];

% Create B-spline basis matrix
matrixa = bsplinebasis_knotsmatrix(params.k, params.numbofknots, allknot);

%% Spatial Grid Setup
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

%% Test Function Support Size Determination
% Find corner points for optimal test function parameters
xsU = cell(1,2);
xsU{1} = xnew;
xsU{2} = tmesh;
max_dxU = 2;

U = {u'};
[corners] = findcornerpts(U{1},xsU);
k_cp = corners{1}(2);
k_order = params.k + 1;

% Spatial test function parameter
a_alpha_a_new = (numbofpoints * deltax * params.tauhat * sqrt(12) * k_order) / (4 * pi * k_cp * sqrt(k_order));

%% Temporal Test Function Construction
k_cp_t = corners{2}(2);
k_time = 3;
k_order_t = k_time + 1;

numbofpoints_t = LenT-1;
a_alpha_a_new_t = (numbofpoints_t * deltat * params.tauhat_t * sqrt(12) * k_order_t) / (4 * pi * k_cp_t * sqrt(k_order_t));

% Temporal test function knots
knots_t = linspace(0, 2*a_alpha_a_new_t,k_time+2);
deltaz_t = knots_t(2)-knots_t(1);
matrixa_t = bsplinebasis_knotsmatrix(k_time, 1, knots_t);

tmesh_s = tmesh';

B_spline_matrix_testfnc_t = zeros(size(tmesh_s,1),size(matrixa_t,2));
for i = 1:size(matrixa_t,2)
    knots_vec_t = matrixa_t(:,i)';
    b2 = spmak(knots_vec_t,1);
    B_spline_matrix_testfnc_t(:,i) = fnval(b2,tmesh_s)';
end

% Temporal test function expansion
boundary_right_t = T;
boundary_left_t = 0;
total_number_testfn_t = floor((boundary_right_t-boundary_left_t)/deltaz_t);

knots_span_space_domain_t = linspace(boundary_left_t, boundary_right_t , total_number_testfn_t+1);
extendknots_t = extendedknots(knots_span_space_domain_t,k_time);
knots_span_space_domain_all_t = [extendknots_t knots_span_space_domain_t];

matrixa_expand_t = bsplinebasis_knotsmatrix(k_time, total_number_testfn_t, knots_span_space_domain_all_t);
matrixa_expand_t = matrixa_expand_t(:,4:end);

t_points_evaluate = tmesh;

B_spline_matrix_testfnc_whole_t = zeros(size(t_points_evaluate,2),size(matrixa_expand_t,2));
for i = 1:size(matrixa_expand_t,2)
    knots_vec = matrixa_expand_t(:,i)';
    b2 = spmak(knots_vec,1);
    B_spline_matrix_testfnc_whole_t(:,i) = fnval(b2,t_points_evaluate)';
end

[timegrid, LenDiffTF_t] = size(B_spline_matrix_testfnc_whole_t);

% 1st derivative of temporal test function
B_spline_matrix_testfnc_whole_t_1st = zeros(size(t_points_evaluate,2), size(matrixa_expand_t,2));
for i = 1:size(matrixa_expand_t,2)
    knots_vec = matrixa_expand_t(:,i)';
    b2 = spmak(knots_vec,1);
    db1 = fnder(b2);
    B_spline_matrix_testfnc_whole_t_1st(:,i) = [fnval(db1,t_points_evaluate)];
end

%% Spatial Test Function Construction
% Spatial test function knots
knots = linspace(0, 2*a_alpha_a_new,params.k+2);
deltaz = knots(2)-knots(1);
matrixa = bsplinebasis_knotsmatrix(params.k, 1, knots);

% Single test function
B_spline_matrix_testfnc = zeros(size(xnew,1),size(matrixa,2));
for i = 1:size(matrixa,2)
    knots_vec = matrixa(:,i)';
    b2 = spmak(knots_vec,1);
    B_spline_matrix_testfnc(:,i) = fnval(b2,xnew)';
end

% Complete spatial test function basis
if mod((boundary_right-boundary_left),deltaz)~=0
    total_number_testfn = floor((boundary_right-boundary_left)/deltaz) + 1;
else
    total_number_testfn = (boundary_right-boundary_left)/deltaz + 1 - 1;
end

knots_span_space_domain = linspace(boundary_left, boundary_right, total_number_testfn+1);
deltaznew = knots_span_space_domain(2) - knots_span_space_domain(1);

extendknots = (-params.k:-1)*deltaznew+(boundary_left);
knots_span_space_domain_all = [extendknots knots_span_space_domain];

matrixa_expand = bsplinebasis_knotsmatrix(params.k, total_number_testfn, knots_span_space_domain_all);

x_points_evaluate = x_points;
extended_x_points_evaluate = (floor((knots_span_space_domain_all(1)-(boundary_left)) / x_spacing) : -1) * x_spacing + (boundary_left);
all_x_points_evaluate = [extended_x_points_evaluate x_points_evaluate];

% Complete spatial test function matrix
B_spline_matrix_testfnc_whole = zeros(size(all_x_points_evaluate,2),size(matrixa_expand,2));
for i = 1:size(matrixa_expand,2)
    knots_vec = matrixa_expand(:,i)';
    b2 = spmak(knots_vec,1);
    B_spline_matrix_testfnc_whole(:,i) = fnval(b2,all_x_points_evaluate)';
end

% Apply periodic boundary conditions
B_spline_matrix_testfnc_whole(end-find(all_x_points_evaluate==boundary_left)+1:end,:) = B_spline_matrix_testfnc_whole(1:find(all_x_points_evaluate==boundary_left),:) + B_spline_matrix_testfnc_whole(end-find(all_x_points_evaluate==boundary_left)+1:end,:);
B_spline_matrix_testfnc_whole_periodic = B_spline_matrix_testfnc_whole(find(all_x_points_evaluate==boundary_left):end,:);

% Derivatives of spatial test functions
B_spline__whole_1stder = zeros(size(all_x_points_evaluate,2),size(matrixa_expand,2));
for i = 1:size(matrixa_expand,2)
    knots_vec = matrixa_expand(:,i)';
    b2 = spmak(knots_vec,1);
    db1 = fnder(b2);
    B_spline__whole_1stder(:,i) = [fnval(db1,all_x_points_evaluate)];
end
B_spline__whole_1stder(end-find(all_x_points_evaluate==boundary_left)+1:end,:) = B_spline__whole_1stder(1:find(all_x_points_evaluate==boundary_left),:) + B_spline__whole_1stder(end-find(all_x_points_evaluate==boundary_left)+1:end,:);
B_spline_whole_1stder_periodic = B_spline__whole_1stder(find(all_x_points_evaluate==boundary_left):end,:);

B_spline_whole_2ndder = zeros(size(all_x_points_evaluate,2),size(matrixa_expand,2));
for i = 1:size(matrixa_expand,2)
    knots_vec = matrixa_expand(:,i)';
    b2 = spmak(knots_vec,1);
    db2 = fnder(b2,2);
    B_spline_whole_2ndder(:,i) = [fnval(db2,all_x_points_evaluate)];
end
B_spline_whole_2ndder(end-find(all_x_points_evaluate==boundary_left)+1:end,:) = B_spline_whole_2ndder(1:find(all_x_points_evaluate==boundary_left),:) + B_spline_whole_2ndder(end-find(all_x_points_evaluate==boundary_left)+1:end,:);
B_spline_whole_2ndder_periodic = B_spline_whole_2ndder(find(all_x_points_evaluate==boundary_left):end,:);

B_spline_whole_3rdder = zeros(size(all_x_points_evaluate,2),size(matrixa_expand,2));
for i = 1:size(matrixa_expand,2)
    knots_vec = matrixa_expand(:,i)';
    b2 = spmak(knots_vec,1);
    db3 = fnder(b2,3);
    B_spline_whole_3rdder(:,i) = [fnval(db3,all_x_points_evaluate)];
end
B_spline_whole_3rdder(end-find(all_x_points_evaluate==boundary_left)+1:end,:) = B_spline_whole_3rdder(1:find(all_x_points_evaluate==boundary_left),:) + B_spline_whole_3rdder(end-find(all_x_points_evaluate==boundary_left)+1:end,:);
B_spline_whole_3rdder_periodic = B_spline_whole_3rdder(find(all_x_points_evaluate==boundary_left):end,:);

B_spline_whole_4thder = zeros(size(all_x_points_evaluate,2),size(matrixa_expand,2));
for i = 1:size(matrixa_expand,2)
    knots_vec = matrixa_expand(:,i)';
    b2 = spmak(knots_vec,1);
    db3 = fnder(b2,4);
    B_spline_whole_4thder(:,i) = [fnval(db3,all_x_points_evaluate)];
end
B_spline_whole_4thder(end-find(all_x_points_evaluate==boundary_left)+1:end,:) = B_spline_whole_4thder(1:find(all_x_points_evaluate==boundary_left),:) + B_spline_whole_4thder(end-find(all_x_points_evaluate==boundary_left)+1:end,:);
B_spline_whole_4thder_periodic = B_spline_whole_4thder(find(all_x_points_evaluate==boundary_left):end,:);

%% Dictionary Building - Inner Products
% Basis and test function matrices
bspline_basis_matrix = B_spline_matrix_periodic;
bspline_basis_matrix_1stder = B_spline_1stder_periodic;
bspline_basis_matrix_2ndder = B_spline_2ndder_periodic;
bspline_basis_matrix_3rdder = B_spline_3rdder_periodic;
bspline_basis_matrix_4thder = B_spline_4thder_periodic;
[LENVP, LENBasis] = size(bspline_basis_matrix);

bspline_testfnc_mtx = B_spline_matrix_testfnc_whole_periodic;
bspline_testfnc_mtx_1stder = B_spline_whole_1stder_periodic;
bspline_testfnc_mtx_2ndder = B_spline_whole_2ndder_periodic;
bspline_testfnc_mtx_3rdder = B_spline_whole_3rdder_periodic;
bspline_testfnc_mtx_4thder = B_spline_whole_4thder_periodic;
[LENTF, LENdiffTF] = size(bspline_testfnc_mtx);

% Value of (phi.*p)
Comb_bspline_basis_matrix = repmat(bspline_basis_matrix,LENdiffTF,1);
Value_prod_basistest = zeros(LENVP*LENdiffTF,LENBasis);
for i = 1:LENdiffTF
    Value_prod_basistest(((i-1)*LENTF+1):(i*LENTF),:) = Comb_bspline_basis_matrix(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx(:,i);
end

% Value of (phi.*p)'
Comb_Value_diff1_Bsplinebasisfunction = repmat(bspline_basis_matrix_1stder,LENdiffTF,1);
Comb_Value_Bsplinebasisfunction = repmat(bspline_basis_matrix,LENdiffTF,1);
Value_diff1_prod_basistest = zeros(LENVP*LENdiffTF,LENBasis);
for i = 1:LENdiffTF
    Value_diff1_prod_basistest(((i-1)*LENTF+1):(i*LENTF),:) = Comb_Value_diff1_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx(:,i) + Comb_Value_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_1stder(:,i);
end

% Value of (phi.*p)''
Comb_Value_diff2_Bsplinebasisfunction = repmat(bspline_basis_matrix_2ndder,LENdiffTF,1);
Comb_Value_diff1_Bsplinebasisfunction = repmat(bspline_basis_matrix_1stder,LENdiffTF,1);
Comb_Value_Bsplinebasisfunction = repmat(bspline_basis_matrix,LENdiffTF,1);
Value_diff2_prod_basistest = zeros(LENVP*LENdiffTF,LENBasis);
for i = 1:LENdiffTF
    Value_diff2_prod_basistest(((i-1)*LENTF+1):(i*LENTF),:) = Comb_Value_diff2_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx(:,i) + 2.*Comb_Value_diff1_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_1stder(:,i) + Comb_Value_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_2ndder(:,i);
end

% Value of (phi.*p)'''
Comb_Value_diff3_Bsplinebasisfunction = repmat(bspline_basis_matrix_3rdder,LENdiffTF,1);
Comb_Value_diff2_Bsplinebasisfunction = repmat(bspline_basis_matrix_2ndder,LENdiffTF,1);
Comb_Value_diff1_Bsplinebasisfunction = repmat(bspline_basis_matrix_1stder,LENdiffTF,1);
Comb_Value_Bsplinebasisfunction = repmat(bspline_basis_matrix,LENdiffTF,1);
Value_diff3_prod_basistest = zeros(LENVP*LENdiffTF,LENBasis);
for i = 1:LENdiffTF
    Value_diff3_prod_basistest(((i-1)*LENTF+1):(i*LENTF),:) = Comb_Value_diff3_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx(:,i) + 3.*Comb_Value_diff2_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_1stder(:,i) + 3.*Comb_Value_diff1_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_2ndder(:,i) + Comb_Value_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_3rdder(:,i);
end

% Value of (phi.*p)''''
Comb_Value_diff4_Bsplinebasisfunction = repmat(bspline_basis_matrix_4thder,LENdiffTF,1);
Comb_Value_diff3_Bsplinebasisfunction = repmat(bspline_basis_matrix_3rdder,LENdiffTF,1);
Comb_Value_diff2_Bsplinebasisfunction = repmat(bspline_basis_matrix_2ndder,LENdiffTF,1);
Comb_Value_diff1_Bsplinebasisfunction = repmat(bspline_basis_matrix_1stder,LENdiffTF,1);
Comb_Value_Bsplinebasisfunction = repmat(bspline_basis_matrix,LENdiffTF,1);
Value_diff4_prod_basistest = zeros(LENVP*LENdiffTF,LENBasis);
for i = 1:LENdiffTF
    Value_diff4_prod_basistest(((i-1)*LENTF+1):(i*LENTF),:) = Comb_Value_diff4_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx(:,i) + 4.*Comb_Value_diff3_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_1stder(:,i) + 6.*Comb_Value_diff2_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_2ndder(:,i) + 4.* Comb_Value_diff1_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_3rdder(:,i) + Comb_Value_Bsplinebasisfunction(((i-1)*LENTF+1):(i*LENTF),:).*bspline_testfnc_mtx_4thder(:,i);
end

%% Feature Matrix Construction
Grid = xnew;
LenGrid = length(Grid);
Griddiff = Grid(2)-Grid(1);

[row_prod_basistest, col_prod_basistest] = size(Value_prod_basistest);

% Feature 1: 1; inner product < phi.*p , vector1 >
innerprod1matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
vector1 = ones(LenT-4,LENTF);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod1matrix(((j-1)*(LenT-4)+1):j*(LenT-4),i) = sum(Value_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*vector1'*Griddiff,1)';
    end
end

% New feature 1: 1; inner product < phi.*p(x)*p(t) , vector1 >
innerprod1matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod1matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod1matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 2: u; inner product < phi.*p , u >
innerprod2matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod2matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(Value_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*u_1'.*Griddiff,1)';
    end
end

% New feature 2: u; inner product < phi.*p(x)*p(t) , u >
innerprod2matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod2matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod2matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 3: u_x; inner product < phi.*p , u_x > ---> < -(phi.*p)_x , u > (integration by part)
innerprod3matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod3matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(-1.*Value_diff1_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*u_1'*Griddiff,1)';
    end
end

% New feature 3: u_x: inner product < phi(x).*p(x)p(t) , u_x > ---> < -(phi(x).*p(x))_x*p(t) , u > (integration by part)
innerprod3matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod3matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod3matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 4: u_xx; inner product < phi.*p , u_xx > ---> < (phi.*p)_xx , u > (integration by part)
innerprod4matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod4matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(Value_diff2_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*u_1'*Griddiff,1)';
    end
end

% New feature 4: u_xx: inner product < phi(x).*p(x)p(t) , u_xx > ---> < (phi(x).*p(x))_xx*p(t) , u > (integration by part)
innerprod4matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod4matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod4matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 5: u_xxx; inner product < phi.*p , u_xxx > ---> < -(phi.*p)_xxx , u > (integration by part)
innerprod5matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod5matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(-1.*Value_diff3_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*u_1'*Griddiff,1)';
    end
end

% New feature 5: u_xxx: inner product < phi(x).*p(x)p(t) , u_xxx > ---> - < (phi(x).*p(x))_xxx*p(t) , u > (integration by part)
innerprod5matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod5matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod5matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 6: u_xxxx; inner product < phi.*p , u_xxxx > ---> < (phi.*p)_xxxx , u > (integration by part)
innerprod6matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod6matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(Value_diff4_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*u_1'*Griddiff,1)';
    end
end

% New feature 6: u_xxxx: inner product < phi(x).*p(x)p(t) , u_xxxx > --->  < (phi(x).*p(x))_xxxx*p(t) , u > (integration by part)
innerprod6matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod6matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod6matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 7: u^2; inner product < phi.*p , u^2 >
innerprod7matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod7matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(Value_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^2)'*Griddiff,1)';
    end
end

% New feature 7: u^2: inner product < phi(x).*p(x)p(t) , u^2>
innerprod7matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod7matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod7matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 8: u*u_x, which is equivalent to 0.5*(u^2)_x; inner product < phi.*p, u*u_x > = < phi.*p, 0.5*u^2_x > = -0.5*< (phi.*p)_x , u^2 > (integration by part)
innerprod8matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod8matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = -0.5*sum(Value_diff1_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^2)'*Griddiff,1)';
    end
end

% New feature 8: u^2_x: inner product < phi(x).*p(x)p(t) , u*u_x > = < phi(x).*p(x)p(t), 0.5*u^2_x > = -0.5*< (phi.*p)_x*p(t) , u^2 >
innerprod8matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod8matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod8matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 9: (u^2)_xx; inner product < phi.*p, (u^2)_xx > ---> < (phi.*p)_xx , u^2 > (integration by part)
innerprod9matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod9matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(Value_diff2_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^2)'*Griddiff,1)';
    end
end

% New feature 9: (u^2)_xx: inner product < phi(x).*p(x)p(t) , (u^2)_xx > = < (phi(x).*p(x)p(t))_xx, u^2 >
innerprod9matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod9matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod9matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 10: (u^2)_xxx; inner product < phi.*p, (u^2)_xxx > ---> - < (phi.*p)_xxx , u^2 > (integration by part)
innerprod10matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod10matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = -1*sum(Value_diff3_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^2)'*Griddiff,1)';
    end
end

% New feature 10: (u^2)_xxx: inner product < phi(x).*p(x)p(t) , (u^2)_xxx > = < (phi(x).*p(x)p(t))_xxx, u^2 >
innerprod10matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod10matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod10matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 11: (u^2)_xxxx; inner product < phi.*p, (u^2)_xxxx > ---> < (phi.*p)_xxxx , u^2 > (integration by part)
innerprod11matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod11matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(Value_diff4_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^2)'*Griddiff,1)';
    end
end

% New feature 11: (u^2)_xxxx: inner product < phi(x).*p(x)p(t) , (u^2)_xxxx > = < (phi(x).*p(x)p(t))_xxxx, u^2 >
innerprod11matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod11matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod11matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 12: u^3; inner product < phi.*p , u^3 >
innerprod12matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod12matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(Value_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^3)'*Griddiff,1)';
    end
end

% New feature 12: u^3: inner product < phi(x).*p(x)p(t) , u^3>
innerprod12matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod12matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod12matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 13: (u^3)_x; inner product < phi.*p , (u^3)_x > ---> < -(phi.*p)_x , u^3 > (integration by part)
innerprod13matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod13matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = -sum(Value_diff1_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^3)'*Griddiff,1)';
    end
end

% New feature 13: (u^3)_x: inner product < phi(x).*p(x)p(t) , (u^3)_x > ---> < -(phi(x).*p(x)p(t))_x , u^3 > (integration by part)
innerprod13matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod13matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod13matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 14: (u^3)_xx; inner product < phi.*p , (u^3)_xx > ---> < (phi.*p)_xx , u^3 > (integration by part)
innerprod14matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod14matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(Value_diff2_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^3)'*Griddiff,1)';
    end
end

% New feature 14: (u^3)_xx: inner product < phi(x).*p(x)p(t) , (u^3)_xx > ---> < (phi(x).*p(x)p(t))_xx , u^3 > (integration by part)
innerprod14matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod14matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod14matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 15: (u^3)_xxx; inner product < phi.*p , (u^3)_xxx > ---> < -(phi.*p)_xxx , u^3 > (integration by part)
innerprod15matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod15matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = -sum(Value_diff3_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^3)'*Griddiff,1)';
    end
end

% New feature 15: (u^3)_xxx: inner product < phi(x).*p(x)p(t) , (u^3)_xxx > ---> < -(phi(x).*p(x)p(t))_xxx , u^3 > (integration by part)
innerprod15matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod15matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod15matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

% Feature 16: (u^3)_xxxx; inner product < phi.*p , (u^3)_xxxx > ---> < (phi.*p)_xxxx , u^3 > (integration by part)
innerprod16matrix = zeros((LenT-4)*LENdiffTF,col_prod_basistest);
u_1 = u(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod16matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i) = sum(Value_diff4_prod_basistest(((j-1)*LENTF+1):(j*LENTF),i).*(u_1.^3)'*Griddiff,1)';
    end
end

% New feature 16: (u^3)_xxxx: inner product < phi(x).*p(x)p(t) , (u^3)_xxx > ---> < -(phi(x).*p(x)p(t))_xxx , u^3 > (integration by part)
innerprod16matrix_all = zeros(LENdiffTF*LenDiffTF_t, col_prod_basistest);
B_spline_matrix_testfnc_whole_t_1 = B_spline_matrix_testfnc_whole_t(1:end-4,:);

for j = 1:LENdiffTF
    for i = 1:col_prod_basistest
        innerprod16matrix_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),i) = sum(innerprod16matrix(((j-1)*(LenT-4)+1):(j*(LenT-4)),i).*B_spline_matrix_testfnc_whole_t_1.*deltatgrid,1)';
    end
end

%% Linear System Construction
% Left-hand side matrix
linearsystemlhs_all = [innerprod1matrix_all,innerprod2matrix_all,innerprod3matrix_all,innerprod4matrix_all,innerprod5matrix_all,innerprod6matrix_all,innerprod7matrix_all,innerprod8matrix_all,innerprod9matrix_all,innerprod10matrix_all,innerprod11matrix_all,innerprod12matrix_all,innerprod13matrix_all,innerprod14matrix_all,innerprod15matrix_all,innerprod16matrix_all];

% Right-hand side vector
linearsystemrhs_pending = zeros((LenT)*LENdiffTF,1);
for j = 1:LENdiffTF
    linearsystemrhs_pending(((j-1)*(LenT)+1):(j*(LenT)),:) = sum(bspline_testfnc_mtx(:,j).*u'.*Griddiff,1)';
end

linearsystemrhs_all = zeros(LENdiffTF*LenDiffTF_t,1);
for j = 1:LENdiffTF
    linearsystemrhs_all(((j-1)*LenDiffTF_t+1):(j*LenDiffTF_t),:) = -sum(linearsystemrhs_pending(((j-1)*(LenT)+1):(j*(LenT))).*B_spline_matrix_testfnc_whole_t_1st.*deltatgrid,1)';
end

%% Group Sparse Identification with Trimming
numberofEXP = 1;
sparsitylevellist = zeros(numberofEXP,1);
indexbasis = cell(numberofEXP,1);
c_set = cell(numberofEXP,1);
RR_set = cell(numberofEXP,1);
kcp_set = zeros(1,numberofEXP);
linearsystemlhs_set = cell(1,numberofEXP);
linearsystemrhs_set = cell(1,numberofEXP);

for ij = 1:size(sparsitylevellist,1)
    % Trimming with WeakIdent
    Tau = params.Tau;
    display_tex = params.display_tex;
    sparsitylevel = 6;
    supportList = cell(sparsitylevel,1);

    linearsystemrhs_all_normalized = linearsystemrhs_all./vecnorm(linearsystemrhs_all);
    linearsystemlhs_all_normalized = linearsystemlhs_all./vecnorm(linearsystemlhs_all);

    for i=1:sparsitylevel
        support = groupSP(col_prod_basistest,i, linearsystemlhs_all_normalized, linearsystemrhs_all_normalized);
        if display_tex == 1
            disp(' ')
            disp(['SP -- Sparsity level is    : ', num2str(i)])
            disp(['SP -- Support (Coef index) : ', num2str(support')])
        end

        support_index_strat = (support-1)*col_prod_basistest+1;
        support_index_end = support*col_prod_basistest;
        support_cell = cell(size(support_index_strat,2),1);
        for j = 1: size(support_index_strat,2)
            support_cell{j} = support_index_strat(j):support_index_end(j);
        end
        support_cell_mtx = cell2mat(support_cell);
        support_cell_mtx_trans = support_cell_mtx';
        support_cell_mtx_trans = support_cell_mtx_trans(:);

        linearsystemlhs_reg = linearsystemlhs_all+(1e-3)*eye(size(linearsystemlhs_all));
        cPred_tilda = linearsystemlhs_reg(:,support_cell_mtx_trans)\linearsystemrhs_all;

        cPred_tilda_p = reshape(cPred_tilda,col_prod_basistest,size(support_index_strat,2))';
        ni = zeros(size(support_index_strat,2),1);

        for p = 1:size(support_cell_mtx,1)
            ni(p) = vecnorm(linearsystemlhs_reg(:,support_cell_mtx(p,:))*cPred_tilda_p(p,:)');
        end

        trimScore = ni/max(ni);

        if display_tex == 1
            disp(['The trimming scores are    : ', num2str(trimScore)])
        end
        supportList{i} = support;

        while length(support) > 1
            idxOfLeastImportantFeature = (trimScore == min(trimScore));
            idxOfLeastImportantFeature_idx = find(trimScore == min(trimScore));
            idxOfLeastImportantFeature_idx_start = (idxOfLeastImportantFeature_idx-1)*col_prod_basistest+1;
            idxOfLeastImportantFeature_idx_end = idxOfLeastImportantFeature_idx*col_prod_basistest;

            if min(trimScore) > Tau
                break
            end

            while sum(idxOfLeastImportantFeature) > 1
                temp = find(idxOfLeastImportantFeature == 1);
                idxOfLeastImportantFeature(temp(1)) = 0;
            end

            support_cell_mtx_trans(idxOfLeastImportantFeature_idx_start:idxOfLeastImportantFeature_idx_end) = [];
            support_cell_mtx_trans_Trim = reshape(support_cell_mtx_trans,col_prod_basistest,size(support_cell_mtx_trans,1)/col_prod_basistest)';

            cPred_tilda = linearsystemlhs_reg(:,support_cell_mtx_trans)\linearsystemrhs_all;

            cPred_tilda_p = reshape(cPred_tilda,col_prod_basistest,size(support_cell_mtx_trans,1)/col_prod_basistest)';

            ni = zeros(size(support_cell_mtx_trans,1)/col_prod_basistest,1);

            for p_t = 1:size(support_cell_mtx_trans,1)/col_prod_basistest
                ni(p_t) = vecnorm(linearsystemlhs_reg(:,support_cell_mtx_trans_Trim(p_t,:))*cPred_tilda_p(p_t,:)');
            end

            trimScore = ni/max(ni);

            if display_tex == 1
                disp(' ')
                disp(['For a smaller support (Coef index) : ', num2str(support')])
                disp(['Trimming score                     : ', num2str(trimScore)]);
            end

            support = support_cell_mtx_trans(col_prod_basistest:col_prod_basistest:length(support_cell_mtx_trans))/col_prod_basistest;
            supportList{i} = support';
        end
    end

    % RR combine with Trimming
    rho = params.rho;
    M = col_prod_basistest;
    linearsystemlhs_normlized = linearsystemlhs_all./vecnorm(linearsystemlhs_all);
    linearsystemrhs_normlized = linearsystemrhs_all./vecnorm(linearsystemrhs_all);

    R_k = zeros(size(supportList,1),1);

    for rt = 1:size(supportList,1)
        coeflist_normalized = zeros(size(linearsystemlhs_all,2),1);
        Ldahad = supportList{rt};
        Ldahad_start = (Ldahad-1)*M+1;
        Ldahad_end = Ldahad*M;
        Ldahad_cell = cell(size(Ldahad_start,2),1);
        for j = 1: size(Ldahad_start,2)
            Ldahad_cell{j} = Ldahad_start(j):Ldahad_end(j);
        end
        Ldahad_cell_mtx = cell2mat( Ldahad_cell );
        Ldahad_cell_mtx_trans = Ldahad_cell_mtx';
        Ldahad_cell_mtx_trans = Ldahad_cell_mtx_trans(:);

        coefchad = linearsystemlhs_normlized(:,Ldahad_cell_mtx_trans)\linearsystemrhs_normlized;
        ti = 0;
        for i = Ldahad
            ti = ti+1;
            coeflist_normalized((i-1)*M+1:i*M) = coefchad((ti-1)*M+1:ti*M);
        end
        R_k(rt) = (norm(linearsystemlhs_normlized*coeflist_normalized-linearsystemrhs_normlized,2))^2;
    end

    L = 3;
    klimit = size(supportList,1)-L;

    RR = zeros(klimit,1);
    for i = 1:klimit
        RR(i) = (R_k(i)-R_k(i+L))/(L*R_k(1));
    end

    % Choose the smallest sparsity k
    [~, opt_k_IDX]=max(RR<rho);

    RR_set{ij} = RR;
    kcp_set(ij) = k_cp;

    % Apply groupSP
    splevel = opt_k_IDX;
    [index2basis2_all,coefficient2basis2_all] = groupSP(col_prod_basistest,splevel,linearsystemlhs_all,linearsystemrhs_all);

    index2basis2_all;
    coefficient2basis2_all;

    % Reconstruct coefficients
    XOld_all = zeros(size(linearsystemlhs_all,2),1);
    startidx = (index2basis2_all-1)*M+1;
    endidx = index2basis2_all*M;

    for i = 1:length(startidx)
        XOld_all(startidx(i):endidx(i)) = coefficient2basis2_all((i-1)*M+1:i*M);
    end

    sparsitylevel = size(linearsystemlhs_all,2)/col_prod_basistest;
    if size(XOld_all,1) ~= col_prod_basistest*sparsitylevel
        zerosToAdd = col_prod_basistest*sparsitylevel-size(XOld_all,1);
        XOld_all = [XOld_all; zeros(zerosToAdd,1)];
    end

    sparsitylevellist(ij) = splevel;
    indexbasis{ij} = index2basis2_all;
    c_set{ij} = XOld_all;
    linearsystemlhs_set{ij} = linearsystemlhs_all;
    linearsystemrhs_set{ij} = linearsystemrhs_all;
end

%% Results Compilation
results.sparsitylevellist = sparsitylevellist;
results.indexbasis = indexbasis;
results.c_set = c_set;
results.RR_set = RR_set;
results.kcp_set = kcp_set;
results.linearsystemlhs_set = linearsystemlhs_set;
results.linearsystemrhs_set = linearsystemrhs_set;
results.col_prod_basistest = col_prod_basistest;
results.bspline_basis_matrix = bspline_basis_matrix;
results.N = numbofpoints;
results.xmesh = xmesh;
results.tmesh = tmesh;
results.LENBasis = LENBasis;
results.LENdiffTF = LENdiffTF;
results.LenDiffTF_t = LenDiffTF_t;  % Temporal test function dimension
results.LenT = LenT;
results.LenX = LenX;
results.params = params;

%% Error Analysis
optimal_sp_level = 2;
all_RR = RR_set';
all_RR_mtx = zeros(optimal_sp_level, numel(all_RR));

for jj = 1:numel(all_RR)
    all_RR_mtx(:,jj) = all_RR{jj}(1:optimal_sp_level);
end

results.all_RR_mtx = all_RR_mtx;
results.mean_RR = mean(all_RR_mtx,2);

% Coefficient matrix
c_mtx = cell2mat(c_set');

%% Error Metrics Calculation
E_2 = zeros(numberofEXP,1);
Truth_IDX = [3,4]; % Assuming features 3 and 4 are the true coefficients

for kk = 1:numberofEXP
    coef_index = indexbasis{kk};
    startPT = (coef_index-1)*col_prod_basistest+1;
    endPT = coef_index*col_prod_basistest;
    coef1IDX = startPT(1):endPT(1);
    coef2IDX = startPT(2):endPT(2);
    coef_col = c_mtx(:,kk);
    coef1_recovery = bspline_basis_matrix*coef_col(coef1IDX);
    coef2_recovery = bspline_basis_matrix*coef_col(coef2IDX);
    coef1_exact = -3*(sin(2*xmesh*pi)+3)';                      % Exact varying coefficient
    coef2_exact = 0.2*ones(1,numbofpoints+1)';                  % Exact constant coefficient
    recover_both = [coef1_recovery;coef2_recovery];
    exact_both = [coef1_exact;coef2_exact];
    E_2(kk) = norm(recover_both-exact_both,2)/norm(exact_both,2);
end

results.E_2 = E_2;

% True Positive Rate (TPR)
TPR = zeros(numberofEXP,1);
for kk = 1:numberofEXP
    coef_index = indexbasis{kk};
    coef_index = sort(coef_index);
    TPR(kk) = sum(coef_index == Truth_IDX)/optimal_sp_level;
end
results.TPR = TPR;

% Positive Predictive Value (PPV)
PPV = zeros(numberofEXP,1);
for kk = 1:numberofEXP
    coef_index = indexbasis{kk};
    coef_index = sort(coef_index);
    PPV(kk) = sum(coef_index == Truth_IDX)/length(coef_index);
end
results.PPV = PPV;

% Residual Error
E_res = zeros(numberofEXP,1);
for kk = 1:numberofEXP
    coef_col = c_mtx(:,kk);
    E_res(kk) = norm(linearsystemlhs_set{kk}*coef_col-linearsystemrhs_set{kk},2)/norm(linearsystemrhs_set{kk},2);
end
results.E_res = E_res;

%% Final Results Summary
if params.display_tex
    fprintf('\n=== Weak Varying Coefficient Identification Results ===\n');
    fprintf('Sparsity Level: %d\n', sparsitylevellist(1));
    fprintf('Selected Features: [%s]\n', num2str(indexbasis{1}'));
    fprintf('Reconstruction Error (E₂): %.4f\n', E_2(1));
    fprintf('True Positive Rate (TPR): %.4f\n', TPR(1));
    fprintf('Positive Predictive Value (PPV): %.4f\n', PPV(1));
    fprintf('Residual Error (E_res): %.4f\n', E_res(1));
    fprintf('=====================================================\n');
end

end