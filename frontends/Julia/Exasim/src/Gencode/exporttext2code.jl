function exporttext2code(pde, mesh, dest="")
    getfield(parentmodule(@__MODULE__), :Preprocessing).checkconformalinterface(pde)
    if isempty(dest)
        if hasproperty(pde, :exporttext2code) && !isempty(getproperty(pde, :exporttext2code))
            dest = getproperty(pde, :exporttext2code)
        elseif hasproperty(pde, :exportt2c) && !isempty(getproperty(pde, :exportt2c))
            dest = getproperty(pde, :exportt2c)
        else
            error("exporttext2code: no destination (pass dest or set pde.exporttext2code).")
        end
    end

    dest = abspath(dest)
    mkpath(dest)

    println("Export Exasim Text2Code package to $dest ...")
    if pde isa AbstractVector
        mesh isa AbstractVector || error("exporttext2code: coupled export requires mesh to be a vector.")
        length(pde) == length(mesh) || error("exporttext2code: pde and mesh vectors must have the same length.")
        length(pde) >= 2 || error("exporttext2code: coupled export requires at least two models.")
        for i in eachindex(pde)
            _t2c_export_single!(pde[i], mesh[i], dest, string(i), length(pde), i)
        end
        !isempty(pde[1].interactions) && _t2c_write_interactions(pde[1].interactions, joinpath(dest,"interaction.txt"))
        _t2c_write_readme(dest; coupled=true, nmodels=length(pde))
    else
        _t2c_export_single!(pde, mesh, dest, "", 1, 0)
        _t2c_write_readme(dest)
    end

    println("Exported Text2Code package: $dest")
    return dest
end

function _t2c_write_interactions(interactions, filename)
    keys=(:domains,:type,:interface1,:condition1,:fluxmap1,:interface2,:condition2,:fluxmap2)
    open(filename,"w") do io
        for (ordinal,entry) in enumerate(interactions)
            println(io,"// interaction $ordinal")
            for key in keys
                value=getproperty(entry,key)
                if key in (:domains,:fluxmap1,:fluxmap2)
                    println(io,string(key)," = [",join(Int.(vec(value)),", "),"];")
                else
                    println(io,string(key)," = ",Int(value),";")
                end
            end
        end
    end
end

function _t2c_export_single!(pde, mesh, dest, suffix="", nmodels=1, modelslot=0)
    _t2c_infer_dimensions!(pde, mesh)
    if !_t2c_empty(_t2c_getapp(pde,"interactions",[]))
        _t2c_setapp!(pde,"interactionfile","interaction.txt")
        _t2c_setapp!(pde,"numdomains",nmodels)
    end
    if isempty(String(_t2c_getapp(pde, "model", ""))) && !_t2c_empty(_t2c_getapp(pde, "pdemodel", ""))
        _t2c_setapp!(pde, "model", _t2c_getapp(pde, "pdemodel", ""))
    end
    if modelslot > 0
        _t2c_setapp!(pde, "builtinmodelID", _t2c_modelid(pde, modelslot))
    elseif Int(_t2c_getapp(pde, "builtinmodelID", 0)) == 0
        _t2c_setapp!(pde, "builtinmodelID", 0)
    end
    _t2c_setapp!(pde, "frontendgenerated", 0)

    pdemodelname = "pdemodel" * suffix * ".txt"
    pdeappname = "pdeapp" * suffix * ".txt"
    genpdemodel(pde, joinpath(dest, pdemodelname))

    files = _t2c_write_binaries(mesh, dest, suffix)
    pdeapp_source = pde
    materialdatabase = strip(String(_t2c_getapp(pde, "materialdatabase", "")))
    if !isempty(materialdatabase)
        packaged = "materialdatabase" * suffix * ".bin"
        process_materialdatabase(pde, dest, packaged)
        pdeapp_source = _t2c_pde_dict(pde)
        pdeapp_source["materialdatabase"] = packaged
    end
    _t2c_write_pdeapp(pdeapp_source, mesh, files, joinpath(dest, pdeappname), pdemodelname)
    return pde
end

function _t2c_modelid(pde, modelslot)
    id = Int(_t2c_getapp(pde, "builtinmodelID", 0))
    id > 0 && return id
    modelid = Int(_t2c_getapp(pde, "modelid", -1))
    modelid >= 0 && return modelid
    return 100 + modelslot - 1
end

function _t2c_pde_dict(pde)
    if pde isa AbstractDict
        return Dict{String,Any}(string(k) => v for (k, v) in pde)
    end
    app = Dict{String,Any}()
    for name in fieldnames(typeof(pde))
        app[string(name)] = getfield(pde, name)
    end
    return app
end

function _t2c_infer_dimensions!(app, mesh)
    p = _t2c_get(mesh, :p)
    if !isnothing(p)
        nd = size(p, 1)
        _t2c_setapp!(app, "nd", nd)
        _t2c_setapp!(app, "ncx", nd)
    else
        nd = Int(_t2c_getapp(app, "nd", 1))
    end
    _t2c_infer_model_dimensions!(app)
    ncu = Int(_t2c_getapp(app, "ncu", 1))
    model = lowercase(String(_t2c_getapp(app, "model", _t2c_getapp(app, "pdemodel", "ModelD"))))
    nc = model == "modelc" ? ncu : ncu * (nd + 1)
    nc = max(Int(_t2c_getapp(app, "nc", nc)), nc)
    _t2c_setapp!(app, "nc", nc)
    _t2c_setapp!(app, "ncq", max(nc - ncu, 0))

    vdg = _t2c_get(mesh, :vdg)
    if isnothing(vdg) || isempty(vdg)
        vdg = _t2c_get(mesh, :odg)
    end
    if !isnothing(vdg) && !isempty(vdg)
        _t2c_setapp!(app, "nco", size(vdg, 2))
    end
    wdg = _t2c_get(mesh, :wdg)
    if !isnothing(wdg) && !isempty(wdg)
        _t2c_setapp!(app, "ncw", size(wdg, 2))
    end
    return app
end

function _t2c_infer_model_dimensions!(app)
    modelfile = String(_t2c_getapp(app, "modelfile", ""))
    pdemodel = !isempty(modelfile) && isdefined(Main, Symbol(modelfile)) ?
               getfield(Main, Symbol(modelfile)) : Main
    ncx = Int(_t2c_getapp(app, "ncx", _t2c_getapp(app, "nd", 1)))
    x = [SymPy.symbols("xdg$i") for i in 1:ncx]
    physicsparam = vec(_t2c_getapp(app, "physicsparam", []))
    externalparam = vec(_t2c_getapp(app, "externalparam", _t2c_getapp(app, "uinf", [])))
    mu = [SymPy.symbols("param$i") for i in 1:length(physicsparam)]
    eta = [SymPy.symbols("uinf$i") for i in 1:length(externalparam)]
    if isdefined(pdemodel, :initu)
        value = pdemodel.initu(x, mu, eta)
        _t2c_setapp!(app, "ncu", value isa AbstractArray ? length(value) : 1)
    end
    if isdefined(pdemodel, :initv)
        value = pdemodel.initv(x, mu, eta)
        _t2c_setapp!(app, "nco", value isa AbstractArray ? length(value) : 1)
    end
    return app
end

function _t2c_getapp(app, key, default)
    app isa AbstractDict && return get(app, key, get(app, Symbol(key), default))
    sym = Symbol(key)
    return hasproperty(app, sym) ? getproperty(app, sym) : default
end

function _t2c_setapp!(app, key, value)
    if app isa AbstractDict
        app[key] = value
    else
        setproperty!(app, Symbol(key), value)
    end
end

function _t2c_write_binaries(mesh, dest, suffix="")
    files = Dict{String,String}("meshfile" => "grid" * suffix * ".bin")
    p = _t2c_get(mesh, :p)
    t = _t2c_get(mesh, :t)
    isnothing(p) && error("exporttext2code: mesh must contain p array.")
    isnothing(t) && error("exporttext2code: mesh must contain t array.")
    _t2c_writebin(joinpath(dest, files["meshfile"]), vcat(collect(size(p)), collect(size(t)), vec(p), vec(t)))

    optional = [
        (:dgnodes, "xdgfile", "xdg" * suffix * ".bin"),
        (:udg, "udgfile", "udg" * suffix * ".bin"),
        (:wdg, "wdgfile", "wdg" * suffix * ".bin"),
    ]
    for (meshkey, appkey, filename) in optional
        value = _t2c_get(mesh, meshkey)
        if !isnothing(value) && !isempty(value)
            _t2c_writebin(joinpath(dest, filename), vcat(collect(size(value)), vec(value)))
            files[appkey] = filename
        end
    end
    # Julia's native frontend calls external variables `odg`; Text2Code and
    # the backend input contract call the corresponding file/field `vdg`.
    vdg = _t2c_get(mesh, :vdg)
    if isnothing(vdg) || isempty(vdg)
        vdg = _t2c_get(mesh, :odg)
    end
    if !isnothing(vdg) && !isempty(vdg)
        filename = "vdg" * suffix * ".bin"
        _t2c_writebin(joinpath(dest, filename), vcat(collect(size(vdg)), vec(vdg)))
        files["vdgfile"] = filename
    end
    return files
end

function _t2c_write_pdeapp(pde, mesh, files, path, modelfile="pdemodel.txt")
    app = _t2c_pde_dict(pde)
    app["modelfile"] = modelfile
    app["meshfile"] = files["meshfile"]
    for key in ["xdgfile", "udgfile", "vdgfile", "wdgfile"]
        if haskey(files, key)
            app[key] = files[key]
        else
            pop!(app, key, nothing)
        end
    end

    app["discretization"] = Int(app["hybrid"]) == 1 ? "hdg" : "ldg"
    app["NewtonIter"] = get(app, "NLiter", get(app, "NewtonIter", 20))
    app["NewtonTol"] = get(app, "NLtol", get(app, "NewtonTol", 1e-6))
    app["GMRESiter"] = get(app, "linearsolveriter", get(app, "GMRESiter", 200))
    app["GMREStol"] = get(app, "linearsolvertol", get(app, "GMREStol", 1e-3))
    app["ncv"] = get(app, "nco", get(app, "ncv", 0))
    if !haskey(app, "AVsmoothingIter") && haskey(app, "AVsmoothingInter")
        app["AVsmoothingIter"] = app["AVsmoothingInter"]
    end
    app["frontendgenerated"] = 0
    if haskey(app, "physicsparamsweep") && !_t2c_empty(app["physicsparamsweep"])
        app["physicsparamcases"] = _t2c_normalize_sweep_cases(app["physicsparamsweep"], length(vec(app["physicsparam"])))
    end

    boundaryconditions = _t2c_get(mesh, :boundarycondition)
    if !isnothing(boundaryconditions)
        app["boundaryconditions"] = boundaryconditions
    end
    app["boundaryexpressions"] = _t2c_normalize_expressions(
        _t2c_string_list(_t2c_get(mesh, :boundaryexpr), "boundaryexpr"))

    curved = _t2c_get(mesh, :curvedboundary)
    app["curvedboundaries"] = isnothing(curved) ? [] : curved
    curvedexpr = _t2c_get(mesh, :curvedboundaryexprs)
    if isnothing(curvedexpr)
        curvedexpr = _t2c_get(mesh, :curvedboundaryexpr)
    end
    if isnothing(curvedexpr)
        curvedexpr = fill("", length(vec(app["boundaryconditions"])))
    end
    app["curvedboundaryexprs"] = _t2c_normalize_expressions(
        _t2c_string_list(curvedexpr, "curvedboundaryexpr"))

    _t2c_add_periodic!(app, mesh)
    app["interfaceconditions"] = something(_t2c_get(mesh, :interfacecondition), [])

    keys = [
        "model", "modelfile", "meshfile", "xdgfile", "udgfile", "vdgfile", "wdgfile",
        "uniformrefinementlevel", "materialdatabase",
        "discretization", "platform", "mpiprocs", "debugmode", "runmode", "modelnumber",
        "interactionfile", "numdomains",
        "builtinmodelID", "frontendgenerated",
        "nodetype", "ncu", "ncv", "ncw", "neb", "nfb", "linearproblem", "subproblem",
        "saveParaview", "physicsparamwarmstart", "tdep", "wave", "porder", "pgauss",
        "temporalscheme", "torder", "nstage", "convStabMethod", "diffStabMethod",
        "rotatingFrame", "viscosityModel", "SGSmodel", "ALE", "AV", "AVdistfunction", "distanceboundaryconditions", "AVsmoothingIter",
        "AVsmoothingMethod", "AVHelmholtzCoeff", "AVcontinuationIter",
        "AVcontinuationLogScale", "AVcoeffStart", "AVcoeffEnd", "frozenAVflag", "nonlinearsolver",
        "linearsolver", "NewtonIter", "NewtonTol",
        "GMRESiter", "NewtonGMRESfirst", "NewtonGMRESgrowth", "GMRESrestart", "GMREStol", "GMRESortho", "ppdegree", "RBdim",
        "matvecorder", "matvectol", "precMatrixType", "preconditioner", "compositehdg", "compositebatchsize", "compositebc", "time",
        "NLparam", "tau", "dt", "dae_alpha", "dae_beta", "dae_gamma", "dae_epsilon",
        "dae_steps", "dae_dt", "physicsparam", "physicsparamcases", "externalparam",
        "vindx", "avparam1", "avparam2", "stgNmode", "stgchem", "stgib", "stgdata", "stgparam",
        "boundaryconditions", "boundaryexpressions", "curvedboundaries",
        "curvedboundaryexprs", "periodicboundaries1", "periodicexprs1",
        "periodicboundaries2", "periodicexprs2", "interfaceconditions",
        "interfacefluxmap", "interfacetype", "wmModelIDs", "wmBoundaries", "wmDistances",
        "saveSolFreq", "saveSolOpt", "timestepOffset", "saveSolBouFreq", "ibs", "saveSolBouLoc",
        "compudgavg", "extFhat", "extUhat", "extStab", "saveResNorm",
    ]

    # ibs may be a vector of boundaries: `ibs = [1, 3];` for >= 2 entries,
    # otherwise the scalar form. saveSolBouLoc: 0 = face nodes, 1 = face Gauss points.
    if haskey(app, "ibs")
        ibsv = [Int(round(b)) for b in (app["ibs"] isa Number ? [app["ibs"]] : vec(collect(app["ibs"])))]
        app["ibs"] = length(ibsv) >= 2 ? ibsv : (isempty(ibsv) ? 0 : ibsv[1])
    end
    if haskey(app, "saveSolBouLoc") && !(app["saveSolBouLoc"] in (0, 1))
        error("exporttext2code: saveSolBouLoc must be 0 (face nodes) or 1 (face Gauss points).")
    end

    open(path, "w") do io
        for key in keys
            if haskey(app, key) && !_t2c_empty(app[key])
                println(io, key * " = " * _t2c_format_value(app[key], key) * ";")
            end
        end
    end
end

function _t2c_add_periodic!(app, mesh)
    periodic = _t2c_get(mesh, :periodicboundary)
    if isnothing(periodic) || length(periodic) == 0
        app["periodicboundaries1"] = []
        app["periodicboundaries2"] = []
        app["periodicexprs1"] = []
        app["periodicexprs2"] = []
        return
    end

    b1 = Int[]
    b2 = Int[]
    e1 = String[]
    e2 = String[]
    for row in eachrow(periodic)
        push!(b1, row[1])
        append!(e1, _t2c_periodic_expr(row[2]))
        push!(b2, row[3])
        append!(e2, _t2c_periodic_expr(row[4]))
    end
    app["periodicboundaries1"] = b1
    app["periodicboundaries2"] = b2
    app["periodicexprs1"] = e1
    app["periodicexprs2"] = e2
end

function _t2c_periodic_expr(expr)
    values = _t2c_normalize_expressions(
        _t2c_string_list([expr], "periodic expression"))
    values[1] == "xy" && return ["x", "y"]
    values[1] == "xz" && return ["x", "z"]
    values[1] == "yz" && return ["y", "z"]
    return values
end

function _t2c_get(obj, key::Symbol)
    if obj isa AbstractDict
        return get(obj, key, get(obj, string(key), nothing))
    end
    return hasproperty(obj, key) ? getproperty(obj, key) : nothing
end

function _t2c_writebin(filename, data)
    open(filename, "w") do io
        write(io, Float64.(data))
    end
end

function _t2c_string_list(value, label)
    isnothing(value) && return String[]
    value isa AbstractString && return [String(value)]
    out = String[]
    for item in vec(value)
        if !(item isa AbstractString)
            error("exporttext2code: $label entries must be strings for Text2Code export.")
        end
        push!(out, String(item))
    end
    return out
end

function _t2c_normalize_expressions(values)
    return [replace(value, ".^" => "^", ".*" => "*", "./" => "/") for value in values]
end

function _t2c_normalize_sweep_cases(spec, nparam)
    if spec isa AbstractDict
        haskey(spec, :samples) && return _t2c_normalize_sweep_cases(spec[:samples], nparam)
        haskey(spec, "samples") && return _t2c_normalize_sweep_cases(spec["samples"], nparam)
        haskey(spec, :values) && return _t2c_normalize_sweep_cases(spec[:values], nparam)
        haskey(spec, "values") && return _t2c_normalize_sweep_cases(spec["values"], nparam)
        grid = haskey(spec, :grid) ? spec[:grid] : (haskey(spec, "grid") ? spec["grid"] : nothing)
        if !isnothing(grid)
            length(grid) == nparam || error("physicsparamsweep grid must have one value vector per physics parameter.")
            meshgrids = Iterators.product((vec(g) for g in grid)...)
            cases = zeros(Float64, length(collect(meshgrids)), nparam)
            for (i, point) in enumerate(Iterators.product((vec(g) for g in grid)...))
                cases[i, :] .= collect(point)
            end
            return cases
        end
        error("physicsparamsweep dict must contain samples, values, or grid.")
    end
    arr = Float64.(spec)
    if ndims(arr) == 1
        arr = nparam == 1 ? reshape(arr, :, 1) : reshape(arr, 1, :)
    end
    size(arr, 2) == nparam || error("Each physicsparamsweep row must contain $nparam physics parameters.")
    all(isfinite, arr) || error("physicsparamsweep cases must contain finite numeric values.")
    return arr
end

function _t2c_empty(value)
    value isa AbstractString && return isempty(value)
    try
        return length(value) == 0
    catch
        return false
    end
end

function _t2c_format_value(value, key="")
    value isa AbstractString && return "\"" * String(value) * "\""
    value isa Bool && return string(Int(value))
    value isa Integer && return string(value)
    value isa AbstractFloat && return _t2c_format_float(value)
    if key == "physicsparamcases" && value isa AbstractMatrix
        rows = String[]
        for i in 1:size(value, 1)
            push!(rows, join([_t2c_format_float(Float64(v)) for v in value[i, :]], " "))
        end
        return "[" * join(rows, "; ") * "]"
    end
    vals = collect(vec(value))
    isempty(vals) && return "[]"
    if all(v -> v isa AbstractString, vals)
        return "[" * join(["\"" * String(v) * "\"" for v in vals], ", ") * "]"
    end
    return "[" * join([_t2c_format_float(Float64(v)) for v in vals], ", ") * "]"
end

function _t2c_format_float(value)
    number = Float64(value)
    if isfinite(number) && isinteger(number) && typemin(Int) <= number <= typemax(Int)
        return string(Int(number))
    end
    return string(number)
end

function _t2c_write_readme(dest; coupled=false, nmodels=1)
    text = """
# Exasim Text2Code Export

This directory contains high-level Text2Code inputs exported from an Exasim frontend.

Generated files:

- `pdemodel.txt`: PDE model definition consumed by Text2Code.
- `pdeapp.txt`: application, mesh, solver, output, and runtime configuration.
- `grid.bin`: mesh coordinates and connectivity.
- `xdg.bin`, `udg.bin`, `vdg.bin`, `wdg.bin`: optional field data written only when present.
- `materialdatabase.bin`: optional material-property database packaged when `pde.materialdatabase` is specified.

Regenerate the application with:

```sh
/path/to/exasim-prefix/bin/text2code pdeapp.txt
```

The `vdg.bin` file stores external variables. In backend data structures these are also called `odg`.
"""
    if coupled
        text *= """

Coupled export:

- This package contains $nmodels coupled model definitions (`pdeapp*.txt`, `pdemodel*.txt`, `grid*.bin`).
- Coupled material databases, when present, use model-specific names such as `materialdatabase1.bin`.
"""
    end
    open(joinpath(dest, "README.md"), "w") do io
        write(io, text)
    end
end
