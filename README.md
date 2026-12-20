# Hyperbolic Busemann Evolutionary Algorithm (HBEA)

This repository provides the MATLAB implementation of **HBEA** and the data for the HV convergence curves in Fig. 5.

> **Paper title:** An Evolutionary Algorithm Based on Busemann Decomposition in Hyperbolic Space for Many-Objective Optimization

---

## Abstract

As the number of objectives increases, dominance pressure weakens, Euclidean neighborhood information can become less discriminative, and guidance based on reference vectors may degrade on irregular Pareto fronts. HBEA maps normalized objective residuals into the Poincaré ball and evaluates each solution at fixed boundary anchors using Busemann functions. It decomposes the resulting fingerprint into a mean component that couples radial position with anchor alignment and a centered component that captures contrasts across anchor responses. These components guide environmental and mating selection. Experiments on the WFG and MaF benchmarks and on combinatorial optimization problems show competitive performance. HBEA achieves the best average Friedman rank for both HV and IGD on WFG and MaF at 10, 15, and 20 objectives.

## How to Run the Experiment

1. Install [PlatEMO 4.13](https://github.com/BIMK/PlatEMO/releases/tag/v4.13) and add it to the MATLAB path. The reported runs used MATLAB R2024a.
2. Place `HBEA.m` in the PlatEMO multi-objective optimization algorithms directory.
3. Launch the PlatEMO interface from the MATLAB command window.

   ```matlab
   platemo
   ```

4. Select **HBEA**, choose the test problem and settings, and start the run. HBEA uses a default reference radius of 0.6 and counts initialization toward the evaluation budget. The effective budget is capped at 100,000 evaluations.

For example, the following runs the 20-objective WFG9 configuration used for the HBEA curve in Fig. 5.

```matlab
rng(20261212,'twister');
problem = WFG9('M',20,'D',29,'N',210,'maxFE',100000);
algorithm = HBEA('parameter',{0.6},'save',10,'outputFcn',@(~,~)[]);
rng(20261212,'twister');
algorithm.Solve(problem);
assert(problem.FE == 100000);
```

## Figure 5 Data

Fig. 5 shows HV curves for nine algorithms on WFG2, WFG6, WFG7, and WFG9 at 10, 15, and 20 objectives. The target population sizes are 220, 240, and 210, respectively, and the decision dimension is `D = M + 9`. Each archived run uses the Twister seed `20261212` for problem construction and resets to the same seed before optimization. All runs end at 100,000 evaluations. HV is evaluated with one million Monte Carlo samples, using the independent seed `20261213 + j` for snapshot `j`, from 1 to 10.

- [Figure5_HV.csv](Figure5_HV.csv) contains the plotted HV values and actual evaluation counts. Group the rows by `Problem`, `M`, and `Algorithm`, then plot `HV` against `FE`.
- The [WFG2](Figure5_WFG2_Runs.mat), [WFG6](Figure5_WFG6_Runs.mat), [WFG7](Figure5_WFG7_Runs.mat), and [WFG9](Figure5_WFG9_Runs.mat) files each contain 27 runs with 10 saved populations per run. Load the variable `runs` to access the populations, HV values, and seed information. For example, use `load('Figure5_WFG9_Runs.mat','runs')` for WFG9.

---

## Citation

If you use HBEA or the archived data, please cite the following paper.

Hongwen Xu and Lin Yang. *An Evolutionary Algorithm Based on Busemann Decomposition in Hyperbolic Space for Many-Objective Optimization*. The DOI will be added when available.

## Contact

For questions about the implementation or data, please contact Lin Yang at 15765057075@163.com.
