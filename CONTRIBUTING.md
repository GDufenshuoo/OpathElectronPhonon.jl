# Development

Resolve Opath 0.1 and FeynmanVernonBath 1.1 with `scripts/setup.jl` before testing. CI pins both revisions. Check changes to Opath.Core against the pinned root revision.

- `model/` contains real symmetric couplings, builders and free oscillator thermodynamics.
- `fields/` connects the scalar covariance and fixed-spin centering.
- `sampling/` implements path scheduling, propagation and coupled-grid extrapolation.
- `observables/` implements canonical traces, midpoint estimators and signed statistics.

Keep comparisons with the one-site displacement, decoupled Opath thermal FCI, truncated dimer diagonalization and serial path seeds. Keep BLAS at one thread when threading over paths.

## Test and build

Use Julia 1.10 for fast checks, Julia 1.12 for full tests and Node 22 for the site.

```sh
export JULIA_LOAD_PATH='@:@stdlib' JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
OPATH_ELPH_TEST_PROFILE=fast julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=. scripts/check_examples.jl
julia --project=. docs/make.jl
npm --prefix docs ci
npm --prefix docs run build
python3 scripts/check_site.py
```

Maintain identical heading IDs in both languages. The examples and the API include are generated from Julia sources. Copy `docs/site/elph/`, `docs/shared/elph/` and `docs/site/.vitepress/theme/PolaronFigure.vue` to the matching unified site directories. Keep the shared navigation and theme. Build that site and run `python3 scripts/check_site.py /path/to/site/.vitepress/dist`. Publish only the generated static files.
