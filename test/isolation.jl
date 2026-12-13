@testset "Root isolation and exports" begin
    @test all(s -> isdefined(OpathElectronPhonon, s), names(OpathElectronPhonon))
    src_root = dirname(pathof(Opath))
    for (dir, _, files) in walkdir(src_root), f in files
        endswith(f, ".jl") || continue
        @test !occursin(r"\bOpathElectronPhonon\b", read(joinpath(dir, f), String))
    end
end
