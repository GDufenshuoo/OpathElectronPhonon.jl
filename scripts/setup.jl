using Pkg, TOML

length(ARGS) in (0, 2) || error("Usage: julia scripts/setup.jl [Opath.jl FeynmanVernonBath.jl]")
package = dirname(@__DIR__)
deps = TOML.parsefile(joinpath(package, "Project.toml"))["deps"]
specs = PackageSpec[]
for (i, name) in enumerate(("Opath", "FeynmanVernonBath"))
    path = isempty(ARGS) ? joinpath(dirname(package), name * ".jl") : abspath(ARGS[i])
    project = joinpath(path, "Project.toml")
    isfile(project) || error("Missing $project. Supply both standalone checkouts.")
    metadata = TOML.parsefile(project)
    get(metadata, "uuid", nothing) == deps[name] || error("Expected standalone $name at $path")
    push!(specs, PackageSpec(; path))
end
Pkg.activate(package)
Pkg.develop(specs)
Pkg.instantiate()
