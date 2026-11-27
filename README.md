# BRF-TO

BRF-TO (B-spline Radius Field Topology Optimization) is a MATLAB implementation of a two-dimensional, body-fitted topology optimization method. It represents a structure using multiple variable-width B-spline components. Each component has a centerline that defines its path and an independently interpolated radius field that controls the material distribution around it. The design variables are the centerline control-point coordinates and radius values. Their number depends on the spline parameterization and stays fixed when the finite element mesh is regenerated.

## Algorithm

1. **Initialize the geometry.** The benchmark starts with a set of B-spline centerlines and radius values. Both the positions of the centerlines and the widths of the components can change during optimization.
2. **Construct the tubular fields.** For each evaluation point, the code starts from a sampled centerline point, refines the projection parameter by Newton–Raphson iteration, and compares the candidate with the two endpoints. It evaluates the centerline distance D and the local radius R at the selected parameter. The difference R − D defines the material transition for an isolated component.
3. **Evaluate structural performance.** A Kreisselmeier–Steinhauser (KS) function smoothly aggregates the component fields. A smoothed Heaviside projection maps the aggregate field to element densities for finite element analysis. The benchmark problems minimize compliance subject to a prescribed material volume fraction.
4. **Update the design and mesh.** The Method of Moving Asymptotes (MMA) updates the geometry variables using the computed sensitivities. At selected stages, the algorithm extracts the projected material interface and regenerates the triangular mesh to follow the evolving boundary. The projection becomes sharper as optimization progresses, gradually reducing the region of intermediate density.

The tubular field is an intermediate approximation for mapping spline geometry to the analysis mesh. Point classification can differ from an independently reconstructed boundary when nearby portions of a centerline compete for the same point and have substantially different radii.

## Run the MATLAB examples

The manuscript examples were run with MATLAB R2023b. The code uses spline routines from Curve Fitting Toolbox and nearest-neighbor search from Statistics and Machine Learning Toolbox. Keep the companion data and sparse-assembly files with the scripts, including `randommatrixmc.mat` and `fsparse.mexw64`. The supplied MEX binary is for 64-bit Windows. Other platforms require a compatible build of `fsparse`.

From the folder containing the scripts, run a benchmark in MATLAB.

```matlab
BRFTO_CANV20(160, 100, 0.20)
BRFTO_CANV50(160, 100, 0.50)
BRFTO_MBB(240, 80, 0.50)
```

The first two examples are cantilever beams with target volume fractions of 20% and 50%. The third is a Messerschmitt–Bölkow–Blohm (MBB) beam with a 50% target. The functions set their benchmark dimensions and target fractions internally. The 20% cantilever also reads `parameters.json` for settings such as initialization and move limits.

The benchmark scripts report the objective and volume fraction during optimization and save iteration histories. Run `run_three_cases` to inspect the geometric representation separately. It compares the projection-based field with a boundary-based reference on three spline configurations and writes figures and a numerical summary to `results/`.

## Citation

If you use this code in research, please cite the accompanying manuscript by Zicheng Zhuang and coauthors, *A novel body-fitted method for controllable and fabrication-aware topology optimization using multiple wide B-splines*.
