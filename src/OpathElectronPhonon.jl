"""Fixed-spin thermal electron–phonon models with retarded Gaussian fields."""
module OpathElectronPhonon

using Base.Threads: Atomic, atomic_add!, nthreads
using FeynmanVernonBath
using LinearAlgebra
using Opath
using Random
using Statistics

include("model/types.jl")
include("model/thermodynamics.jl")
include("model/builders.jl")
include("fields/retardation.jl")
include("fields/centering.jl")
include("observables/canonical.jl")
include("observables/correlations.jl")
include("sampling/propagation.jl")
include("observables/midpoint.jl")
include("sampling/path.jl")
include("sampling/setup.jl")
include("sampling/single.jl")
include("observables/summary.jl")
include("sampling/solve.jl")
include("sampling/paired.jl")
include("sampling/extrapolation.jl")

export PhononMode, ElectronPhononModel, RetardedPhononKernel
export free_phonon_thermo, hubbard_holstein_model, multiband_superconductor_model
export canonical_one_rdm, measure_path_observables
export run_elph_lrfep, solve_superconducting_lrfep

end # module OpathElectronPhonon
