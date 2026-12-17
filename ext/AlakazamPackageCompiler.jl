"""
`Alakazam.build_sysimage`: a system image of Alakazam and an `alakazam` command using it.
"""
module AlakazamPackageCompiler

using Alakazam, PackageCompiler

# stamp of the manifest and Alakazam's sources; also run by the launcher's check
const _STAMP_CODE = """
function _alakazam_stamp(manifest, src)
    h = Base._crc32c(read(manifest))
    for (root, _, files) in walkdir(src), f in sort(files)
        endswith(f, ".jl") && (h = Base._crc32c(read(joinpath(root, f)), h))
    end
    return h
end
"""
include_string(@__MODULE__, _STAMP_CODE)

# run once while the image is built, so that what it compiles is in the image: everyday operations,
# a little of each, and then the user's own scripts, each in a module and a scratch folder of its
# own
const _WORKLOAD = raw"""
using Alakazam
const _S = Alakazam.Symbolics
function _alakazam_try(f, what)
    try
        f()
    catch err
        @warn "build_sysimage: $what stopped with an error; what it ran so far is kept" exception = err
    end
end
function _alakazam_script(path)
    d = mktempdir()
    f = joinpath(d, basename(path))
    cp(path, f)
    _alakazam_try(() -> Base.include(Module(), f), path)
end
_alakazam_try("tensors, products, simplify, printing") do
    st = IndexSet("_ws_st", 4, upper, Metric)
    μ, ν, ρ, σ, κ = Index(["_wsμ", "_wsν", "_wsρ", "_wsσ", "_wsκ"], st)
    x = Coordinate("_ws_x", [st])
    A(i, p) = Tensor("A", [i => p], x)
    B(i, j) = Tensor("B", [i => lower, j => lower], x)
    S(i, j) = SymmetricTensor("S", [i => upper, j => upper])
    F(i, j) = AntisymmetricTensor("F", [i => lower, j => lower], x)
    E = 2 * A(μ, upper) * B(μ, ν) * S(ν, ρ) + 3 // 2 * A(ρ, upper) - F(σ, κ) * S(σ, κ) * A(ρ, upper)
    simplify(E); hard_simplify(E); collect_terms(E)
    println(devnull, E); to_latex(E)
    open(io -> println(io, E), tempname(), "w")
    simplify(contract_metrics(Metric([μ => lower, ν => lower]) * A(μ, upper) * A(ν, upper)))
    simplify(eliminate_kronecker(KroneckerDelta(μ => upper, ν => lower) * A(ν, upper) * A(μ, lower)))
    lower_all(E)
    D = PartialDerivative("∂", x, ν => lower)
    apply_derivative(D(A(μ, upper) * B(μ, ρ)))
    product_rule(TensorExpression(D(A(μ, upper) * B(μ, ρ))))
    simplify(Gamma(μ => upper) * Gamma(ν => upper) * Gamma(μ => lower))
end
_alakazam_try("replace_pattern") do
    st = IndexSet("_ws_rp", 4, upper, Metric)
    μ, ν, ρ = Index(["_wrμ", "_wrν", "_wrρ"], st)
    w1, w2 = DummyPatternIndex("_wrw1", st), DummyPatternIndex("_wrw2", st)
    A(i, p) = Tensor("A", [i => p])
    B(i, j) = Tensor("B", [i => lower, j => lower])
    E = A(μ, upper) * B(μ, ν) * A(ν, upper) + 2 * A(ρ, upper) * A(ρ, lower)
    replace_pattern(E, TensorTerm(A(w1, upper) * B(w1, w2)), TensorExpression(Tensor("C", [w2 => lower])))
    replace_pattern(E, TensorTerm(A(w1, upper) * A(w1, lower)), 0)
    replace_pattern(E, TensorTerm(A(w1, upper) * A(w1, lower)), 1 // 2)
    replace_pattern(E, "A^{?x}A_{?x}", TensorExpression(Tensor("Z")))
    k(n, p) = Tensor("k", [w1 => p], "$n" => lower)
    K(n, i, p) = Tensor("k", [i => p], "$n" => lower)
    _S.@syms s12
    replace_pattern(TensorExpression(K(1, μ, upper) * K(2, μ, lower)), k(1, upper) * k(2, lower), s12)
end
_alakazam_try("symbolic coefficients and dimensions") do
    _S.@syms e s1 s2
    st = IndexSet("_ws_sy", 4, upper, Metric)
    μ, ν = Index(["_wsyμ", "_wsyν"], st)
    A(i, p) = Tensor("A", [i => p])
    E = (-im * e / (2 * s1)) * A(μ, upper) * A(μ, lower) + e^2 / s2 * A(ν, upper) * A(ν, lower)
    r = simplify(E)
    println(devnull, r); to_latex(r)
    _S.simplify(_S.expand(_S.substitute(first_coef(r), Dict(s1 => s2))))
    D = _S.variable(:_wsD)
    big = IndexSet("_ws_big", (0, 2D), upper, nothing)
    p1 = IndexSet("_ws_p1", (0, D), upper, nothing)
    p2 = IndexSet("_ws_p2", (0, D), upper, nothing)
    Index(["_wsa", "_wsb"], p1); Index(["_wsc", "_wsd"], p2)
    a, = Index(["_wsM"], big)
    split_index(Tensor("P", [a => lower]) * Tensor("Q", [a => upper]), big => (p1, p2))
end
"""

"""See `Alakazam.build_sysimage`."""
function build_sysimage(; scripts=String[], dir=joinpath(first(DEPOT_PATH), "alakazam", "v$(VERSION)"),
                        bindir=joinpath(first(DEPOT_PATH), "bin"))
    project = Base.active_project()
    (project === nothing || !isfile(project)) && error("build_sysimage: no active environment")
    deps = get(Base.parsed_toml(project), "deps", Dict{String,Any}())
    haskey(deps, "Alakazam") || error("build_sysimage: Alakazam is not in the active environment ($project): activate " *
                                      "the environment your scripts run in")
    manifest = Base.project_file_manifest_path(project)
    manifest === nothing && error("build_sysimage: the active environment ($project) has no manifest")
    for s in scripts
        isfile(s) || error("build_sysimage: no script $s")
    end
    pkgs = String["Alakazam"]
    haskey(deps, "Symbolics") && push!(pkgs, "Symbolics")
    dir, bindir = abspath(dir), abspath(bindir)            #the command must find them from any folder
    mkpath(dir)
    mkpath(bindir)
    src = joinpath(pkgdir(Alakazam), "src")
    stamp = _alakazam_stamp(manifest, src)            #taken before building: a change while it builds counts as one
    img = joinpath(dir, "alakazam." * Base.Libc.Libdl.dlext)
    work = joinpath(dir, "workload.jl")
    open(work, "w") do io
        println(io, _WORKLOAD)
        foreach(s -> println(io, "_alakazam_script(", repr(abspath(s)), ")"), scripts)
    end
    PackageCompiler.create_sysimage(pkgs; project=dirname(project), sysimage_path=img, precompile_execution_file=work)
    launcher = _write_launcher(img, dir, bindir, dirname(project), manifest, src, stamp)

    onpath = any(p -> !isempty(p) && Base.samefile(p, bindir), filter(isdir, split(get(ENV, "PATH", ""), Sys.iswindows() ? ';' : ':')))
    println("System image: ", img, " (", round(Int, filesize(img) / 2^20), " MB), for the environment ", dirname(project))
    println("Run a script with it:  alakazam script.jl")
    onpath || println("$bindir is not on your PATH: add it there to run `alakazam` from any folder, or run ", launcher)
    return img
end

# write the `alakazam` command; if the stamp changed it reruns without the image
function _write_launcher(img, dir, bindir, envdir, manifest, src, stamp)
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    check = joinpath(dir, "check.jl")
    write(check, """
        #written by Alakazam.build_sysimage, run by the `alakazam` command before the script
        let
        $_STAMP_CODE
            now = try
                _alakazam_stamp($(repr(manifest)), $(repr(src)))
            catch
                nothing
            end
            if now != $(repr(stamp))
                println(stderr, "alakazam: Alakazam or its environment has changed since the system image was built, so ",
                        "it is not used (to build it again: Alakazam.build_sysimage())")
                jl = Base.julia_cmd()
                opts = filter(a -> !startswith(a, "-J"), jl.exec[2:end])
                push!(opts, "--threads=\$(Threads.nthreads(:default)),\$(Threads.nthreads(:interactive))",
                      "--project=" * $(repr(envdir)))
                for (c, a) in Base.unsafe_load_commands(Base.JLOptions().commands)
                    c == 'L' && a == (@__FILE__) || push!(opts, "-\$c", a)
                end
                isempty(PROGRAM_FILE) || push!(opts, PROGRAM_FILE)
                exit(run(ignorestatus(`\$(jl.exec[1]) \$opts \$ARGS`)).exitcode)
            end
        end
        """)
    mkpath(bindir)
    launcher = joinpath(bindir, Sys.iswindows() ? "alakazam.cmd" : "alakazam")
    if Sys.iswindows()
        write(launcher, "@echo off\r\n\"$julia\" --sysimage=\"$img\" --project=\"$envdir\" -L \"$check\" %*\r\n")
    else
        write(launcher, "#!/bin/sh\nexec \"$julia\" --sysimage=\"$img\" --project=\"$envdir\" -L \"$check\" \"\$@\"\n")
        chmod(launcher, 0o755)
    end
    return launcher
end

end
