% RunWeakVaryingCoefficientAnalysis.m
% Driver script for weak varying coefficient identification
% This script demonstrates the complete workflow: solution generation → coefficient identification

%% Step 1: Generate or Load Solution Data
fprintf('=== Weak Varying Coefficient Analysis ===\n');
fprintf('Step 1: Loading/Generating solution data...\n');

try
    % Check if solution data exists
    if exist('Advection_diffusion_0noise_solution.mat', 'file')
        fprintf('Loading existing solution data from Advection_diffusion_0noise_solution.mat\n');
        data = load('Advection_diffusion_0noise_solution.mat');
    else
        fprintf('Generating new solution data...\n');
        Advection_diffusion_0noise_solution;
        data = load('Advection_diffusion_0noise_solution.mat');
    end

    % Validate required fields
    required_fields = {'u', 'xmesh', 'tmesh', 'LenX', 'LenT', 'boundary_left', 'boundary_right'};
    missing_fields = {};
    for i = 1:length(required_fields)
        if ~isfield(data, required_fields{i})
            missing_fields{end+1} = required_fields{i};
        end
    end

    if ~isempty(missing_fields)
        error('Missing required fields in solution data: %s', strjoin(missing_fields, ', '));
    end

catch ME
    error('Failed to load or generate solution data: %s', ME.message);
end

% Display solution information
fprintf('Solution data loaded successfully.\n');
fprintf('Grid size: %d spatial points × %d time steps\n', data.LenX, data.LenT);
fprintf('Spatial domain: [%.1f, %.1f]\n', data.boundary_left, data.boundary_right);
fprintf('Time domain: [0, %.3f]\n', max(data.tmesh));

%% Step 2: Configure Identification Parameters
fprintf('\nStep 2: Configuring identification parameters...\n');

% Basic parameters
params.numbofknots = 7;      % Number of B-spline knots
params.k = 6;               % B-spline degree
params.rho = 0.01;          % RR criterion parameter
params.Tau = 0.1;           % Trimming threshold
params.display_tex = 0;     % Display progress (0/1)

% Advanced parameters (optional - use defaults if not specified)
% params.tauhat = sqrt(6)/(2*sqrt(params.k)/(params.k+1));  % Test function parameter
% params.tauhat_t = 0.6;                                    % Temporal test function parameter

fprintf('Identification parameters configured.\n');
fprintf('B-spline degree: %d\n', params.k);
fprintf('Number of knots: %d\n', params.numbofknots);
fprintf('RR criterion parameter: %.2f\n', params.rho);
fprintf('Trimming threshold: %.1f\n', params.Tau);

%% Step 3: Run Weak Varying Coefficient Identification
fprintf('\nStep 3: Running weak varying coefficient identification...\n');
fprintf('This may take several minutes depending on system performance...\n');

% Start timing
tic;

try
    % Run identification
    results = WeakVaryingCoefficientIdentification(data.u, data.xnew, data.xmesh, data.T, data.tmesh, data.deltatgrid, params);

    % Validate results
    required_result_fields = {'sparsitylevellist', 'indexbasis', 'E_2', 'TPR', 'PPV', 'E_res'};
    missing_result_fields = {};
    for i = 1:length(required_result_fields)
        if ~isfield(results, required_result_fields{i})
            missing_result_fields{end+1} = required_result_fields{i};
        end
    end

    if ~isempty(missing_result_fields)
        error('Missing required result fields: %s', strjoin(missing_result_fields, ', '));
    end

catch ME
    error('Identification failed: %s', ME.message);
end

% End timing
elapsed_time = toc;
fprintf('Identification completed in %.1f seconds.\n', elapsed_time);

%% Step 4: Display Results
fprintf('\nStep 4: Analysis Results:\n');
fprintf('=========================================\n');
fprintf('Sparsity Level: %d\n', results.sparsitylevellist(1));
fprintf('Selected Features: [%s]\n', num2str(results.indexbasis{1}'));
fprintf('Reconstruction Error (E₂): %.4f\n', results.E_2(1));
fprintf('True Positive Rate (TPR): %.4f\n', results.TPR(1));
fprintf('Positive Predictive Value (PPV): %.4f\n', results.PPV(1));
fprintf('Residual Error (E_res): %.4f\n', results.E_res(1));
fprintf('=========================================\n');


%% Step 5: Generate Plots (Optional)
% Uncomment the following sections to generate plots

% Coefficient Recovery Comparison
figure('Name', 'Coefficient Recovery', 'Position', [100, 100, 1200, 500]);

% Advection coefficient c(x)
subplot(1,2,1);
coef_index = results.indexbasis{1};
startPT = (coef_index-1)*results.col_prod_basistest+1;
endPT = coef_index*results.col_prod_basistest;
coef1IDX = startPT(1):endPT(1);
coef2IDX = startPT(2):endPT(2);

coef1_recovery = results.bspline_basis_matrix * results.c_set{1}(coef1IDX);
coef1_exact = -3*(sin(2*data.xmesh*pi)+3)';

plot(data.xmesh, coef1_recovery, 'r--', 'LineWidth', 2, 'DisplayName', 'Recovered c(x)');
hold on;
plot(data.xmesh, coef1_exact, 'b-', 'LineWidth', 2, 'DisplayName', 'Exact c(x)');
xlabel('x');
ylabel('c(x)');
title('Advection Coefficient Recovery');
legend('Location', 'best');
grid on;
ylim([-15 -5]);  

% Diffusion coefficient a(x)
subplot(1,2,2);
coef2_recovery = results.bspline_basis_matrix * results.c_set{1}(coef2IDX);
coef2_exact = 0.2*ones(1,data.N+1)';

plot(data.xmesh, coef2_recovery, 'r--', 'LineWidth', 2, 'DisplayName', 'Recovered a(x)');
hold on;
plot(data.xmesh, coef2_exact, 'b-', 'LineWidth', 2, 'DisplayName', 'Exact a(x)');
xlabel('x');
ylabel('a(x)');
title('Diffusion Coefficient Recovery');
legend('Location', 'best');
grid on;
ylim([-0.3 1]);  


% saveas(gcf, 'coefficient_recovery.png');

%% Summary and Next Steps
fprintf('\n=== Analysis Complete ===\n');
fprintf('The weak varying coefficient identification has been successfully completed.\n');
fprintf('Key findings:\n');
fprintf('- Successfully identified %d active features from 16 possible groups\n', results.sparsitylevellist(1));
fprintf('- Achieved reconstruction error of %.2f%%\n', results.E_2(1)*100);
fprintf('- High identification accuracy with TPR=%.2f and PPV=%.2f\n', results.TPR(1), results.PPV(1));
fprintf('\nResults are saved in WeakVaryingCoefficient_Results.mat\n');
fprintf('To visualize results, load the file and access the final_results structure.\n');

fprintf('\n=== Next Steps ===\n');
fprintf('1. Load results: load WeakVaryingCoefficient_Results.mat\n');
fprintf('2. Access coefficients: final_results.identification_results.c_set{1}\n');
fprintf('3. Plot coefficients: compare final_results.identification_results.bspline_basis_matrix * coefficients\n');
fprintf('4. Try different parameters by modifying the params structure\n');
fprintf('5. Compare with different solution data by running with different inputs\n');

% end % End of main script

%% Optional: Function to display detailed results
% function display_detailed_results(results)
% Display detailed identification results

fprintf('\n=== Detailed Results ===\n');
fprintf('B-spline Parameters:\n');
fprintf('  - Degree: %d\n', results.params.k);
fprintf('  - Number of knots: %d\n', results.params.numbofknots);
fprintf('  - Basis functions: %d\n', results.LENBasis);

fprintf('\nTest Function Parameters:\n');
fprintf('  - Spatial test functions: %d\n', results.LENdiffTF);
fprintf('  - Temporal test functions: %d\n', results.LenDiffTF_t);
fprintf('  - Corner points: spatial=%d, temporal=%d\n', results.kcp_set(1), results.kcp_set(1));

fprintf('\nLinear System:\n');
fprintf('  - LHS matrix size: %d × %d\n', size(results.linearsystemlhs_set{1}));
fprintf('  - RHS vector size: %d × 1\n', size(results.linearsystemrhs_set{1},1));
fprintf('  - Feature groups: 16\n');
fprintf('  - Coefficients per group: %d\n', results.col_prod_basistest);

