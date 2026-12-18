# Install the locked package versions in an environment of the work directory, check that
# they still fit the Subzero to benchmark, and precompile. setup.sh and run.sh run this for
# env-baseline and env-current:
#
#     julia --project=env-<name> install_env.jl <name> <subzero-path> [GPU packages...]
#
# The lock of each environment is manifests/<name>/: its Project.toml and a manifest per
# Julia version (Manifest-v<major.minor>.toml), made by update-manifests.sh. Subzero's path
# in the manifest is replaced by <subzero-path>, because it differs per work directory. Only
# the GPU packages given are precompiled: the others are installed but not used here.
using Pkg, TOML

const NAME = ARGS[1]
const SUBZERO = realpath(ARGS[2])
const GPUS = ARGS[3:end]
const ALL_GPUS = ("CUDA", "AMDGPU")
const LOCK = normpath(joinpath(@__DIR__, "..", "manifests", NAME))
const MANIFEST = "Manifest-v$(VERSION.major).$(VERSION.minor).toml"
const ENV_DIR = dirname(Base.active_project())

isfile(joinpath(LOCK, MANIFEST)) || error("""
    No locked package versions for Julia $(VERSION.major).$(VERSION.minor): \
    $(joinpath(LOCK, MANIFEST)) doesn't exist. Run benchmark/update-manifests.sh \
    with this Julia version to make them, or run with a Julia version that has them \
    ($(join(sort(filter(startswith("Manifest-v"), readdir(LOCK))), ", "))).""")

# The lock with the Subzero path of this work directory. The lock has the path it was made
# with; Pkg writes it as the real path, so it can't be the same everywhere.
with_path(file) = replace(read(file, String), r"path = \"[^\"]*\"" => "path = $(repr(SUBZERO))")
write(joinpath(ENV_DIR, "Project.toml"), with_path(joinpath(LOCK, "Project.toml")))
write(joinpath(ENV_DIR, "Manifest.toml"), with_path(joinpath(LOCK, MANIFEST)))

# The packages and versions of a manifest, without paths
function versions(manifest)
    deps = TOML.parsefile(manifest)["deps"]
    Dict(name => [Dict(k => v for (k, v) in e if k != "path") for e in entries] for (name, entries) in deps)
end
# Resolve, which keeps the locked versions if they fit this Subzero and updates the project's
# hash for the new path. If it changes a version, the lock doesn't fit, e.g. because Subzero
# has a new dependency or compat bound (then Pkg may also fail to resolve).
doesnt_fit(reason) = error("""
    The locked package versions in $LOCK don't fit the Subzero in \
    $SUBZERO: its dependencies or compat bounds changed ($reason). Run \
    benchmark/update-manifests.sh and commit the new lock.""")
try
    Pkg.resolve()
catch e
    e isa Union{Pkg.Types.PkgError, Pkg.Resolve.ResolverError} || rethrow()
    showerror(stderr, e)
    println(stderr)
    doesnt_fit("Pkg's error is above")
end
versions(joinpath(ENV_DIR, "Manifest.toml")) == versions(joinpath(LOCK, MANIFEST)) ||
    doesnt_fit("resolving changes package versions")
Pkg.instantiate()

# Precompile what the benchmarks load: everything in the project except unused GPU packages
deps = keys(TOML.parsefile(joinpath(ENV_DIR, "Project.toml"))["deps"])
Pkg.precompile(sort([p for p in deps if p ∉ ALL_GPUS || p in GPUS]))
