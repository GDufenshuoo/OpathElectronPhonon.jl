using Test
using Base.Threads: nthreads
using LinearAlgebra
using Opath
using FeynmanVernonBath
using OpathElectronPhonon
using Random
using Statistics

profile = get(ENV, "OPATH_ELPH_TEST_PROFILE", "full")
profile in ("fast", "full") || error("Expected fast or full test profile")

@testset verbose=true "OpathElectronPhonon" begin
    include("isolation.jl")
    include("reference.jl")
    include("canonical.jl")
    include("atomic.jl")
    include("integration.jl")
    if profile == "full"
        include("dimer.jl")
        include("multiband.jl")
    end
end
