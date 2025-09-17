# WG_IDENT_demo

# WG_IDENT

This repository contains the separated implementation of the WG-IDENT method for identifying spatially varying coefficients in advection-diffusion equations.

## Overview

1. **Solution Generation** - Creates synthetic data for the advection-diffusion equation
2. **Weak Varying Coefficient Identification** - Core algorithm for coefficient identification
3. **Driver Script** - Orchestrates the complete workflow

## File Structure

```
├── Advection_diffusion_0noise_solution.m     # Solution generation
├── WeakVaryingCoefficientIdentification.m    # Coefficient identification
├── RunWeakVaryingCoefficientAnalysis.m       # Driver script
├── README_Separation.md                      # This documentation
```

## Mathematical Background

The method addresses the advection-diffusion equation:
```
u_t = -c(x)u_x + a(x)u_xx
```

Where:
- `u(x,t)` is the solution field
- `c(x)` is the spatially varying advection coefficient
- `a(x)` is the spatially varying diffusion coefficient

The weak formulation uses test functions φ(x)p(t) and integration by parts to reduce smoothness requirements.

## Usage

### Quick Start

```matlab
% Run the complete analysis
RunWeakVaryingCoefficientAnalysis;
```

### Step-by-Step Usage

#### Step 1. Generate Solution Data
```matlab
% Generate synthetic solution data
Advection_diffusion_0noise_solution;

% This creates: Advection_diffusion_0noise_solution.mat
% Contains: u, xmesh, tmesh, B-spline matrices, exact coefficients
```

#### 2. Run Identification (Basic)
```matlab
% Load solution data
data = load('Advection_diffusion_0noise_solution.mat');

% Run identification with default parameters
results = WeakVaryingCoefficientIdentification(u, xnew, xmesh, T, tmesh, deltatgrid, varargin);
```

#### 3. Run Identification (Advanced)
```matlab
% Configure custom parameters
params.numbofknots = 7;     % Number of B-spline knots
params.k = 6;               % B-spline degree
params.rho = 0.01;          % RR criterion parameter
params.Tau = 0.1;           % Trimming threshold

% Run with parameters
results = WeakVaryingCoefficientIdentification(data.u, data.xnew, data.xmesh, data.T, data.tmesh, data.deltatgrid, params);

```


## Key Features

### Solution Generation (`Advection_diffusion_0noise_solution.m`)
- **PDE Solver**: Finite difference method with periodic boundary conditions
- **B-spline Basis**: Construction of hierarchical B-spline bases up to 4th derivatives
- **Test Functions**: Spatial and temporal test function setup
- **Data Export**: Comprehensive solution data saving

### Coefficient Identification (`WeakVaryingCoefficientIdentification.m`)
- **Weak Formulation**: Integration by parts for derivative terms
- **Group Sparsity**: 16 feature groups for systematic identification
- **Test Function Framework**: Tensor product φ(x)p(t) construction
- **Error Analysis**: Comprehensive error metrics (E₂, TPR, PPV, E_res)
- **Parameter Selection**: Automatic sparsity level selection via RR criterion

### Driver Script (`RunWeakVaryingCoefficientAnalysis.m`)
- **Workflow Management**: Complete analysis pipeline
- **Progress Tracking**: Real-time progress indication
- **Result Visualization**: Optional plotting capabilities
- **Comprehensive Logging**: Detailed analysis summary

## Algorithm Details

### Integration by Parts Strategy
The method systematically applies integration by parts:
```
Feature 3 (u_x):  <φp, u_x>  → <−(φp)_x, u>
Feature 4 (u_xx): <φp, u_xx> → <(φp)_xx, u>
Feature 5 (u_xxx): <φp, u_xxx> → <−(φp)_xxx, u>
Feature 6 (u_xxxx): <φp, u_xxxx> → <(φp)_xxxx, u>
```

### 16 Feature Groups
```
Groups 1-4:   Linear terms (1, u, u_x, u_xx, u_xxx, u_xxxx)
Groups 5-8:   Quadratic terms (u², (u²)_x, (u²)_xx, (u²)_xxx, (u²)_xxxx)
Groups 9-12:  Cubic terms (u³, (u³)_x, (u³)_xx, (u³)_xxx, (u³)_xxxx)
Groups 13-16: Higher-order interactions
```

### Error Metrics
- **E₂**: Relative L² error in coefficient recovery
- **TPR**: True positive rate for feature selection
- **PPV**: Positive predictive value for feature precision
- **E_res**: Residual error for model fitting quality

## Parameters

### Solution Generation
- `numbofknots`: Number of B-spline knots (default: 7)
- `numbofpoints`: Spatial resolution (default: 200)
- `k`: B-spline degree (default: 6)
- `boundary_left/right`: Domain boundaries (default: [0, 2])
- `deltat`: Time step (default: 5e-5)
- `T`: Final time (default: 0.05)

### Coefficient Identification
- `numbofknots`: Number of B-spline knots (default: 7)
- `k`: B-spline degree (default: 6)
- `tauhat`: Test function parameter (auto-calculated)
- `tauhat_t`: Temporal test function parameter (default: 0.6)
- `rho`: RR criterion parameter (default: 0.01)
- `Tau`: Trimming threshold (default: 0.1)
- `display_tex`: Display progress (default: 0)

## Output Files

### Solution Data (`Advection_diffusion_0noise_solution.mat`)
- `u`: Solution matrix (LenT × N+1)
- `xmesh`: Spatial grid
- `tmesh`: Temporal grid
- `Datau_noisy`: Noisy solution (currently noise=0)
- `boundary_left/right`: Domain boundaries
- `B_spline_*_periodic`: B-spline basis matrices
- `ax`, `cuux`: Exact coefficients

### Results (`WeakVaryingCoefficient_Results.mat`)
- `sparsitylevellist`: Optimal sparsity levels
- `indexbasis`: Selected feature indices
- `c_set`: Coefficient vectors
- `E_2`, `TPR`, `PPV`, `E_res`: Error metrics
- `bspline_basis_matrix`: B-spline basis for reconstruction

## Example Results

Typical output from the analysis:
```
=== Analysis Results:
=========================================
Sparsity Level: 2
Selected Features: [3 4]
Reconstruction Error (E₂): 0.0234
True Positive Rate (TPR): 1.0000
Positive Predictive Value (PPV): 1.0000
Residual Error (E_res): 0.0156
=========================================
```

## Validation

Run the comprehensive validation scripts:
```matlab
% Test basic functionality
test_driver;

% Test file structure and implementation
test_separation;
```

These validate:
- File structure and syntax
- Input/output specifications
- Data structure integrity
- Integration by parts implementation
- Parameter consistency
- Error handling and validation
- Documentation completeness

## Comparison with Original

The separated implementation maintains full compatibility with the original `Transport_phixt_0noise.m` while providing:

1. **Modularity**: Clear separation of solution generation and identification
2. **Reusability**: Solutions can be generated once and analyzed multiple times
3. **Flexibility**: Easy parameter modification and testing
4. **Extensibility**: Simple to add new identification methods or solution types
5. **Maintainability**: Cleaner code structure with dedicated responsibilities

## Advanced Usage

### Custom Solution Data
```matlab
% Create your own solution data
u = your_solution_matrix;  % LenT × N+1 matrix
xmesh = your_spatial_grid; % N+1 vector
tmesh = your_temporal_grid;% LenT vector

% Run identification
results = WeakVaryingCoefficientIdentification(u, xmesh, tmesh);
```

### Batch Analysis
```matlab
% Multiple parameter studies
param_values = [0.005, 0.01, 0.02, 0.05];
results_cell = cell(length(param_values), 1);

for i = 1:length(param_values)
    params.rho = param_values(i);
    results_cell{i} = WeakVaryingCoefficientIdentification(u, xmesh, tmesh, params);
end
```

### Integration with Other Methods
The modular structure allows easy integration with:
- Different PDE solvers
- Alternative identification methods
- Custom test function designs
- Various regularization techniques

## Citation

This implementation is based on the weak varying coefficient method for identifying spatially varying coefficients in partial differential equations using B-spline basis functions and group sparsity techniques.

## Contact

For questions or issues regarding this implementation, please refer to the documentation or create an issue in the repository.
