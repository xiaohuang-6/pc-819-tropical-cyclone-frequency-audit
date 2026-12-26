# PC-819. Physical theory for the global annual number of tropical cyclones

For six idealized basins simulate 64 years of seasonally supplied Poisson disturbances and a moist wind-growth process competing with shear, dissipation and random loss. Storm threshold is 17 m/s. Compare four sea temperature offsets and two supply probabilities. The supply is set by assumed area, correlation scale and timescale. No tuning to observed counts or independent test of those assumptions.

Each problem uses its own model function and controls. Treat the simulated distributions and model parameters as conditional experiments.

The four tasks each cover two control cases with 2048 realizations apiece. The indices a = case % 4 and b = case / 4 select parameters in the implementation. The generator seed is 1000003 × problem number + rep. These exploratory model tests use synthetic inputs. They do not establish observational agreement or replace the full open-problem requirements. Compare replicate means, uncertainty, sensitivity to controls and sample counts. A time guard can reduce the realized counts.

Compile with g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve. See run.sbatch for the production invocation. An extra final argument small exercises every control once at reduced cost.

