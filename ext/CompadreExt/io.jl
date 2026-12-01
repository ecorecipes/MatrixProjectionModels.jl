"""
COMPADRE/COMADRE database I/O: `cdb_fetch`, `cdb_load`, `cdb_save`.

Supports structured JSON (`.json`), TOML (`.toml`), CSV (`.csv`),
directory bundles (`metadata.csv` + `matrices.json` + `info.toml`),
JLD2 (`.jld2`), and RData/RDS (`.RData`, `.rdata`, `.rds`).
"""

const COMPADRE_URL = "https://compadre-db.org/Data/CompadreDownload"
const COMADRE_URL = "https://compadre-db.org/Data/ComadreDownload"

# ==============================================================================
# Lightweight self-contained JSON serializer & parser (zero extra dependencies)
# ==============================================================================

function _json_escape(io::IO, s::AbstractString)
    write(io, '"')
    for c in s
        if c == '"'
            write(io, "\\\"")
        elseif c == '\\'
            write(io, "\\\\")
        elseif c == '\b'
            write(io, "\\b")
        elseif c == '\f'
            write(io, "\\f")
        elseif c == '\n'
            write(io, "\\n")
        elseif c == '\r'
            write(io, "\\r")
        elseif c == '\t'
            write(io, "\\t")
        elseif UInt32(c) < 0x20
            write(io, "\\u", lpad(string(UInt32(c); base=16), 4, '0'))
        else
            write(io, c)
        end
    end
    return write(io, '"')
end

function _write_json(io::IO, x)
    if x === nothing || ismissing(x)
        write(io, "null")
    elseif x isa Bool
        write(io, x ? "true" : "false")
    elseif x isa Integer
        print(io, x)
    elseif x isa AbstractFloat
        if isnan(x) || isinf(x)
            write(io, "null")
        else
            print(io, x)
        end
    elseif x isa Real
        print(io, Float64(x))
    elseif x isa AbstractString || x isa Symbol
        _json_escape(io, string(x))
    elseif x isa AbstractMatrix
        write(io, '[')
        nr, nc = size(x)
        for i in 1:nr
            i > 1 && write(io, ',')
            write(io, '[')
            for j in 1:nc
                j > 1 && write(io, ',')
                _write_json(io, x[i, j])
            end
            write(io, ']')
        end
        write(io, ']')
    elseif x isa AbstractVector || x isa Tuple
        write(io, '[')
        for (idx, v) in enumerate(x)
            idx > 1 && write(io, ',')
            _write_json(io, v)
        end
        write(io, ']')
    elseif x isa AbstractDict
        write(io, '{')
        first_item = true
        for (k, v) in x
            first_item || write(io, ',')
            first_item = false
            _json_escape(io, string(k))
            write(io, ':')
            _write_json(io, v)
        end
        write(io, '}')
    else
        _json_escape(io, string(x))
    end
end

mutable struct _JsonParser
    buf::Vector{UInt8}
    pos::Int
end

function _jp_skip_ws!(p::_JsonParser)
    n = length(p.buf)
    while p.pos <= n
        b = p.buf[p.pos]
        if b == UInt8(' ') || b == UInt8('\t') || b == UInt8('\n') || b == UInt8('\r')
            p.pos += 1
        else
            break
        end
    end
end

function _jp_parse_value!(p::_JsonParser)
    _jp_skip_ws!(p)
    p.pos > length(p.buf) && error("Unexpected end of JSON input")
    b = p.buf[p.pos]
    if b == UInt8('{')
        return _jp_parse_object!(p)
    elseif b == UInt8('[')
        return _jp_parse_array!(p)
    elseif b == UInt8('"')
        return _jp_parse_string!(p)
    elseif b == UInt8('t')
        p.pos + 3 <= length(p.buf) && String(p.buf[p.pos:(p.pos + 3)]) == "true" ||
            error("Invalid JSON literal at byte $(p.pos)")
        p.pos += 4
        return true
    elseif b == UInt8('f')
        p.pos + 4 <= length(p.buf) && String(p.buf[p.pos:(p.pos + 4)]) == "false" ||
            error("Invalid JSON literal at byte $(p.pos)")
        p.pos += 5
        return false
    elseif b == UInt8('n')
        p.pos + 3 <= length(p.buf) && String(p.buf[p.pos:(p.pos + 3)]) == "null" ||
            error("Invalid JSON literal at byte $(p.pos)")
        p.pos += 4
        return nothing
    elseif b == UInt8('-') || (UInt8('0') <= b <= UInt8('9'))
        return _jp_parse_number!(p)
    else
        error("Unexpected byte $(Char(b)) in JSON at position $(p.pos)")
    end
end

function _jp_parse_string!(p::_JsonParser)
    p.buf[p.pos] == UInt8('"') || error("Expected '\"' at position $(p.pos)")
    p.pos += 1
    io = IOBuffer()
    n = length(p.buf)
    while p.pos <= n
        b = p.buf[p.pos]
        p.pos += 1
        if b == UInt8('"')
            return String(take!(io))
        elseif b == UInt8('\\')
            p.pos > n && error("Unterminated escape sequence in JSON string")
            esc = p.buf[p.pos]
            p.pos += 1
            if esc == UInt8('"')
                write(io, '"')
            elseif esc == UInt8('\\')
                write(io, '\\')
            elseif esc == UInt8('/')
                write(io, '/')
            elseif esc == UInt8('b')
                write(io, '\b')
            elseif esc == UInt8('f')
                write(io, '\f')
            elseif esc == UInt8('n')
                write(io, '\n')
            elseif esc == UInt8('r')
                write(io, '\r')
            elseif esc == UInt8('t')
                write(io, '\t')
            elseif esc == UInt8('u')
                p.pos + 3 > n && error("Incomplete \\u escape in JSON")
                hex = String(p.buf[p.pos:(p.pos + 3)])
                p.pos += 4
                write(io, Char(parse(UInt32, hex; base=16)))
            else
                error("Invalid escape \\$(Char(esc)) in JSON")
            end
        else
            write(io, b)
        end
    end
    return error("Unterminated JSON string")
end

function _jp_parse_number!(p::_JsonParser)
    start_pos = p.pos
    n = length(p.buf)
    is_float = false
    if p.buf[p.pos] == UInt8('-')
        p.pos += 1
    end
    while p.pos <= n
        b = p.buf[p.pos]
        if UInt8('0') <= b <= UInt8('9')
            p.pos += 1
        elseif b == UInt8('.') || b == UInt8('e') || b == UInt8('E') ||
               b == UInt8('+') || b == UInt8('-')
            is_float = true
            p.pos += 1
        else
            break
        end
    end
    s = String(p.buf[start_pos:(p.pos - 1)])
    return is_float ? parse(Float64, s) : parse(Int, s)
end

function _jp_parse_array!(p::_JsonParser)
    p.pos += 1  # skip '['
    arr = Any[]
    _jp_skip_ws!(p)
    if p.pos <= length(p.buf) && p.buf[p.pos] == UInt8(']')
        p.pos += 1
        return arr
    end
    while true
        push!(arr, _jp_parse_value!(p))
        _jp_skip_ws!(p)
        p.pos > length(p.buf) && error("Unterminated JSON array")
        b = p.buf[p.pos]
        if b == UInt8(',')
            p.pos += 1
        elseif b == UInt8(']')
            p.pos += 1
            return arr
        else
            error("Expected ',' or ']' in JSON array at position $(p.pos)")
        end
    end
end

function _jp_parse_object!(p::_JsonParser)
    p.pos += 1  # skip '{'
    obj = Dict{String,Any}()
    _jp_skip_ws!(p)
    if p.pos <= length(p.buf) && p.buf[p.pos] == UInt8('}')
        p.pos += 1
        return obj
    end
    while true
        _jp_skip_ws!(p)
        key = _jp_parse_string!(p)
        _jp_skip_ws!(p)
        (p.pos <= length(p.buf) && p.buf[p.pos] == UInt8(':')) ||
            error("Expected ':' after key $(repr(key)) in JSON object")
        p.pos += 1
        obj[key] = _jp_parse_value!(p)
        _jp_skip_ws!(p)
        p.pos > length(p.buf) && error("Unterminated JSON object")
        b = p.buf[p.pos]
        if b == UInt8(',')
            p.pos += 1
        elseif b == UInt8('}')
            p.pos += 1
            return obj
        else
            error("Expected ',' or '}' in JSON object at position $(p.pos)")
        end
    end
end

function _parse_json(str::AbstractString)
    p = _JsonParser(Vector{UInt8}(codeunits(String(str))), 1)
    return _jp_parse_value!(p)
end

# ==============================================================================
# Structured record <-> CompadreDB conversion helpers
# ==============================================================================

function _nested_to_matrix(raw)
    raw === nothing && return zeros(Float64, 0, 0)
    raw isa AbstractMatrix &&
        return Float64[ismissing(x) || x === nothing ? NaN : Float64(x) for x in raw]
    raw isa Number && return fill(Float64(raw), 1, 1)
    isempty(raw) && return zeros(Float64, 0, 0)
    if raw[1] isa AbstractVector
        nr = length(raw)
        nc = length(raw[1])
        M = Matrix{Float64}(undef, nr, nc)
        for i in 1:nr, j in 1:nc
            v = raw[i][j]
            M[i, j] = (v === nothing || ismissing(v) ||
                       (v isa AbstractString && lowercase(v) in ("nan", "na"))) ? NaN :
                      Float64(v)
        end
        return M
    else
        vals = Float64[(v === nothing || ismissing(v)) ? NaN : Float64(v) for v in raw]
        d = isqrt(length(vals))
        d * d == length(vals) ||
            throw(ArgumentError("Cannot reshape flat vector of length $(length(vals)) into square matrix"))
        return reshape(vals, d, d)
    end
end

function _matrix_to_nested(M::AbstractMatrix)
    nr, nc = size(M)
    return [[isnan(M[i, j]) ? "NaN" : Float64(M[i, j]) for j in 1:nc] for i in 1:nr]
end

function _stage_classes_to_dicts(stages::Vector{MPM.StageClass})
    return [Dict{String,Any}("organized" => _stage_class_type_str(s.organized),
                             "author" => s.author,
                             "number" => s.number) for s in stages]
end

function _dicts_to_stage_classes(raw)
    (raw === nothing || isempty(raw)) && return MPM.StageClass[]
    out = MPM.StageClass[]
    for (idx, item) in enumerate(raw)
        if item isa AbstractDict
            org = get(item, "organized", get(item, "MatrixClassOrganized", "active"))
            auth = string(get(item, "author", get(item, "MatrixClassAuthor", "")))
            num = Int(get(item, "number", get(item, "MatrixClassNumber", idx)))
            push!(out, MPM.StageClass(_parse_stage_class_type(string(org)), auth, num))
        elseif item isa AbstractString
            push!(out, MPM.StageClass(_parse_stage_class_type(item), "", idx))
        end
    end
    return out
end

function _cdb_to_dict(cdb::CompadreDB)
    meta = MPM.cdb_metadata(cdb)
    mats = CompadreMat[_as_compadre_mat(m) for m in cdb.data.mat]
    mnames = names(meta)
    records = Vector{Dict{String,Any}}(undef, nrow(meta))
    for i in 1:nrow(meta)
        md = Dict{String,Any}()
        for col in mnames
            val = meta[i, col]
            if !ismissing(val) && val !== nothing
                md[col] = val isa Symbol ? string(val) : val
            end
        end
        cm = mats[i]
        records[i] = Dict{String,Any}("metadata" => md,
                                      "matA" => _matrix_to_nested(cm.matA),
                                      "matU" => _matrix_to_nested(cm.matU),
                                      "matF" => _matrix_to_nested(cm.matF),
                                      "matC" => _matrix_to_nested(cm.matC),
                                      "matrixClass" =>
                                          _stage_classes_to_dicts(cm.matrixClass))
    end
    return Dict{String,Any}("version" => getfield(cdb, :version),
                            "db_type" => string(getfield(cdb, :db_type)),
                            "records" => records)
end

function _dict_to_cdb(d::AbstractDict)
    version = string(get(d, "version", "unknown"))
    db_type = Symbol(lowercase(string(get(d, "db_type", "compadre"))))
    recs = get(d, "records", Any[])

    # Collect all metadata column names preserving deterministic order
    col_set = String[]
    for r in recs
        md = get(r, "metadata", Dict{String,Any}())
        for k in keys(md)
            k in col_set || push!(col_set, string(k))
        end
    end

    n = length(recs)
    df = DataFrame()
    for col in col_set
        vals = Vector{Any}(undef, n)
        for i in 1:n
            md = get(recs[i], "metadata", Dict{String,Any}())
            v = get(md, col, missing)
            vals[i] = v === nothing ? missing : v
        end
        df[!, Symbol(col)] = identity.(vals)
    end

    mats = Vector{CompadreMat{Float64}}(undef, n)
    for i in 1:n
        r = recs[i]
        A = _nested_to_matrix(get(r, "matA", nothing))
        U = _nested_to_matrix(get(r, "matU", nothing))
        F = _nested_to_matrix(get(r, "matF", nothing))
        C = _nested_to_matrix(get(r, "matC", nothing))
        if isempty(U) && !isempty(A)
            U = copy(A)
        end
        if isempty(F) && !isempty(A)
            F = zeros(Float64, size(A))
        end
        if isempty(C) && !isempty(A)
            C = zeros(Float64, size(A))
        end
        if isempty(A) && !isempty(U)
            A = U .+ F .+ C
        end
        sc = _dicts_to_stage_classes(get(r, "matrixClass", nothing))
        mats[i] = CompadreMat(A, U, F, C, sc)
    end

    return _assemble_cdb(df, mats; version=version, db_type=db_type)
end

# ==============================================================================
# RData parser for COMPADRE / COMADRE R objects
# ==============================================================================

function _parse_rdata_compadre(raw, path::AbstractString)
    # Unwrap top-level dict (e.g. Dict("compadre" => obj) or Dict("comadre" => obj))
    obj = raw
    db_type = occursin("comadre", lowercase(basename(path))) ? :comadre : :compadre
    if obj isa AbstractDict && length(obj) == 1
        k, v = first(obj)
        if occursin("comadre", lowercase(string(k)))
            db_type = :comadre
        elseif occursin("compadre", lowercase(string(k)))
            db_type = :compadre
        end
        obj = v
    end

    # Case 1: Standard COMPADRE R list with "metadata", "mat", optional "matrixClass", "version"
    if obj isa AbstractDict && haskey(obj, "metadata") && haskey(obj, "mat")
        meta_raw = obj["metadata"]
        df = meta_raw isa DataFrame ? copy(meta_raw) : DataFrame(meta_raw)
        mat_list = obj["mat"]
        mc_list = get(obj, "matrixClass", nothing)
        ver_raw = get(obj, "version", "unknown")
        version = ver_raw isa AbstractDict ? string(get(ver_raw, "Version", "unknown")) :
                  string(ver_raw)

        n = length(mat_list)
        mats = Vector{CompadreMat{Float64}}(undef, n)
        for i in 1:n
            entry = mat_list[i]
            A = _nested_to_matrix(entry["matA"])
            U = _nested_to_matrix(entry["matU"])
            F = _nested_to_matrix(entry["matF"])
            C = _nested_to_matrix(entry["matC"])
            sc = MPM.StageClass[]
            if mc_list !== nothing && i <= length(mc_list) && mc_list[i] !== nothing
                mc = mc_list[i]
                if mc isa DataFrame && nrow(mc) > 0
                    for r in 1:nrow(mc)
                        org = string(mc[r, :MatrixClassOrganized])
                        auth = "MatrixClassAuthor" in names(mc) ?
                               string(mc[r, :MatrixClassAuthor]) : ""
                        num = "MatrixClassNumber" in names(mc) ?
                              Int(mc[r, :MatrixClassNumber]) : r
                        push!(sc, MPM.StageClass(_parse_stage_class_type(org), auth, num))
                    end
                elseif mc isa AbstractDict && haskey(mc, "MatrixClassOrganized")
                    orgs = mc["MatrixClassOrganized"]
                    auths = get(mc, "MatrixClassAuthor", fill("", length(orgs)))
                    nums = get(mc, "MatrixClassNumber", collect(1:length(orgs)))
                    for r in eachindex(orgs)
                        push!(sc,
                              MPM.StageClass(_parse_stage_class_type(string(orgs[r])),
                                             string(auths[r]), Int(nums[r])))
                    end
                end
            end
            mats[i] = CompadreMat(A, U, F, C, sc)
        end
        return _assemble_cdb(df, mats; version=version, db_type=db_type)
    end

    # Case 2: Plain exported dict with parallel vectors "matA", "matU", "matF", "matC"
    if obj isa AbstractDict && haskey(obj, "matA")
        n = length(obj["matA"])
        matA_v = [_nested_to_matrix(x) for x in obj["matA"]]
        matU_v = haskey(obj, "matU") ? [_nested_to_matrix(x) for x in obj["matU"]] :
                 [copy(A) for A in matA_v]
        matF_v = haskey(obj, "matF") ? [_nested_to_matrix(x) for x in obj["matF"]] :
                 [zeros(Float64, size(A)) for A in matA_v]
        matC_v = haskey(obj, "matC") ? [_nested_to_matrix(x) for x in obj["matC"]] :
                 [zeros(Float64, size(A)) for A in matA_v]
        df = DataFrame()
        for (k, v) in obj
            k in ("matA", "matU", "matF", "matC") && continue
            if v isa AbstractVector && length(v) == n
                df[!, Symbol(k)] = v
            end
        end
        return MPM.cdb_build_cdb(matA_v, matU_v, matF_v, matC_v;
                                 metadata=isempty(names(df)) ? nothing : df,
                                 db_type=db_type)
    end

    return throw(ArgumentError("Unrecognized COMPADRE/COMADRE RData structure in $path"))
end

# ==============================================================================
# Public I/O API: cdb_save, cdb_load, cdb_fetch
# ==============================================================================

"""
    cdb_save(cdb::CompadreDB, path::AbstractString) -> String

Save a [`CompadreDB`](@ref) to disk. The output format is inferred from `path`:

- `.json`: structured JSON document containing version, db_type, metadata,
  matrices (`matA`, `matU`, `matF`, `matC`), and stage classes.
- `.toml`: structured TOML document.
- `.jld2`: native Julia JLD2 archive.
- `.csv`: flattened CSV table (via [`cdb_flatten`](@ref)).
- directory (no extension or trailing separator): writes `metadata.csv`,
  `matrices.json`, and `info.toml` inside `path`.
"""
function MPM.cdb_save(cdb::CompadreDB, path::AbstractString)
    p = String(path)
    ext = lowercase(splitext(p)[2])

    if isempty(ext) || isdir(p) || endswith(p, "/") || endswith(p, "\\")
        mkpath(p)
        CSV.write(joinpath(p, "metadata.csv"), MPM.cdb_metadata(cdb))
        d = _cdb_to_dict(cdb)
        mat_records = [Dict{String,Any}("matA" => r["matA"],
                                        "matU" => r["matU"],
                                        "matF" => r["matF"],
                                        "matC" => r["matC"],
                                        "matrixClass" => r["matrixClass"])
                       for r in d["records"]]
        open(joinpath(p, "matrices.json"), "w") do io
            return _write_json(io, mat_records)
        end
        open(joinpath(p, "info.toml"), "w") do io
            return TOML.print(io,
                              Dict("version" => getfield(cdb, :version),
                                   "db_type" => string(getfield(cdb, :db_type))))
        end
        return p
    elseif ext == ".json"
        dir = dirname(p)
        !isempty(dir) && mkpath(dir)
        open(p, "w") do io
            return _write_json(io, _cdb_to_dict(cdb))
        end
        return p
    elseif ext == ".toml"
        dir = dirname(p)
        !isempty(dir) && mkpath(dir)
        open(p, "w") do io
            return TOML.print(io, _cdb_to_dict(cdb))
        end
        return p
    elseif ext == ".csv"
        dir = dirname(p)
        !isempty(dir) && mkpath(dir)
        CSV.write(p, MPM.cdb_flatten(cdb))
        return p
    elseif ext == ".jld2"
        dir = dirname(p)
        !isempty(dir) && mkpath(dir)
        meta = MPM.cdb_metadata(cdb)
        mats = CompadreMat[_as_compadre_mat(m) for m in cdb.data.mat]
        meta_cols = [string(nm) for nm in names(meta)]
        meta_vals = [collect(meta[!, nm]) for nm in names(meta)]
        sc_org = [[_stage_class_type_str(s.organized) for s in m.matrixClass] for m in mats]
        sc_auth = [[s.author for s in m.matrixClass] for m in mats]
        sc_num = [[s.number for s in m.matrixClass] for m in mats]
        JLD2.jldsave(p;
                     version=getfield(cdb, :version),
                     db_type=string(getfield(cdb, :db_type)),
                     meta_cols=meta_cols,
                     meta_vals=meta_vals,
                     matA=[m.matA for m in mats],
                     matU=[m.matU for m in mats],
                     matF=[m.matF for m in mats],
                     matC=[m.matC for m in mats],
                     sc_org=sc_org,
                     sc_auth=sc_auth,
                     sc_num=sc_num)
        return p
    else
        throw(ArgumentError("Unsupported save format $(repr(ext)) for path $(repr(p)). Use .json, .toml, .csv, .jld2, or a directory."))
    end
end

"""
    cdb_load(path::AbstractString) -> CompadreDB

Load a [`CompadreDB`](@ref) from a local file or directory. Supports `.json`,
`.toml`, `.csv` (flattened COMPADRE table), `.jld2`, `.RData`/`.rds`, and
directory bundles (`metadata.csv` + `matrices.json` or `matrices.toml`).
"""
function MPM.cdb_load(path::AbstractString)
    p = String(path)
    (isfile(p) || isdir(p)) || throw(ArgumentError("COMPADRE path does not exist: $p"))

    if isdir(p)
        meta_path = joinpath(p, "metadata.csv")
        isfile(meta_path) || throw(ArgumentError("Directory $p is missing metadata.csv"))
        df = CSV.read(meta_path, DataFrame)
        version = "unknown"
        db_type = :compadre
        info_path = joinpath(p, "info.toml")
        if isfile(info_path)
            info = TOML.parsefile(info_path)
            version = string(get(info, "version", "unknown"))
            db_type = Symbol(lowercase(string(get(info, "db_type", "compadre"))))
        end

        mat_json = joinpath(p, "matrices.json")
        mat_toml = joinpath(p, "matrices.toml")
        raw_mats = if isfile(mat_json)
            _parse_json(read(mat_json, String))
        elseif isfile(mat_toml)
            get(TOML.parsefile(mat_toml), "records", Any[])
        else
            throw(ArgumentError("Directory $p is missing matrices.json or matrices.toml"))
        end

        n = length(raw_mats)
        nrow(df) == n ||
            throw(DimensionMismatch("metadata.csv has $(nrow(df)) rows, but matrices has $n entries"))
        mats = Vector{CompadreMat{Float64}}(undef, n)
        for i in 1:n
            r = raw_mats[i]
            A = _nested_to_matrix(r["matA"])
            U = _nested_to_matrix(r["matU"])
            F = _nested_to_matrix(r["matF"])
            C = _nested_to_matrix(r["matC"])
            sc = _dicts_to_stage_classes(get(r, "matrixClass", nothing))
            mats[i] = CompadreMat(A, U, F, C, sc)
        end
        return _assemble_cdb(df, mats; version=version, db_type=db_type)
    end

    ext = lowercase(splitext(p)[2])
    if ext == ".json"
        d = _parse_json(read(p, String))
        return _dict_to_cdb(d)
    elseif ext == ".toml"
        d = TOML.parsefile(p)
        return _dict_to_cdb(d)
    elseif ext == ".csv"
        df = CSV.read(p, DataFrame)
        "matA" in names(df) ||
            throw(ArgumentError("CSV file $p must contain a matA column"))
        n = nrow(df)
        mats = Vector{CompadreMat{Float64}}(undef, n)
        has_u = "matU" in names(df)
        has_f = "matF" in names(df)
        has_c = "matC" in names(df)
        has_org = "matrixClassOrganized" in names(df)
        has_auth = "matrixClassAuthor" in names(df)
        has_num = "matrixClassNumber" in names(df)
        for i in 1:n
            A = _flat_string_to_matrix(df[i, :matA])
            U = has_u ? _flat_string_to_matrix(df[i, :matU]) : copy(A)
            F = has_f ? _flat_string_to_matrix(df[i, :matF]) : zeros(Float64, size(A))
            C = has_c ? _flat_string_to_matrix(df[i, :matC]) : zeros(Float64, size(A))
            sc = has_org ?
                 _flat_strings_to_stage_classes(df[i, :matrixClassOrganized],
                                                has_auth ? df[i, :matrixClassAuthor] :
                                                missing,
                                                has_num ? df[i, :matrixClassNumber] :
                                                missing) : MPM.StageClass[]
            mats[i] = CompadreMat(A, U, F, C, sc)
        end
        drop_cols = Symbol[Symbol(c)
                           for c in ("matA", "matU", "matF", "matC",
                                     "matrixClassOrganized", "matrixClassAuthor",
                                     "matrixClassNumber") if c in names(df)]
        meta = isempty(drop_cols) ? copy(df) : select(df, Not(drop_cols); copycols=true)
        return _assemble_cdb(meta, mats; version="csv", db_type=:compadre)
    elseif ext == ".jld2"
        return JLD2.jldopen(p, "r") do f
            version = String(f["version"])
            db_type = Symbol(f["db_type"])
            meta_cols = f["meta_cols"]
            meta_vals = f["meta_vals"]
            df = DataFrame()
            for (c, v) in zip(meta_cols, meta_vals)
                df[!, Symbol(c)] = v
            end
            matA_v = f["matA"]
            matU_v = f["matU"]
            matF_v = f["matF"]
            matC_v = f["matC"]
            sc_org = f["sc_org"]
            sc_auth = f["sc_auth"]
            sc_num = f["sc_num"]
            n = length(matA_v)
            mats = Vector{CompadreMat{Float64}}(undef, n)
            for i in 1:n
                sc = [MPM.StageClass(_parse_stage_class_type(sc_org[i][k]),
                                     String(sc_auth[i][k]), Int(sc_num[i][k]))
                      for k in eachindex(sc_org[i])]
                mats[i] = CompadreMat(matA_v[i], matU_v[i], matF_v[i], matC_v[i], sc)
            end
            return _assemble_cdb(df, mats; version=version, db_type=db_type)
        end
    elseif ext in (".rdata", ".rds")
        raw = RData.load(p)
        return _parse_rdata_compadre(raw, p)
    else
        throw(ArgumentError("Unsupported COMPADRE file extension $(repr(ext)) for path $(repr(p))"))
    end
end

"""
    cdb_fetch(source::Union{Symbol,AbstractString}=:compadre;
              save::Bool=false,
              destination::Union{Nothing,AbstractString}=nothing,
              cache_dir::Union{Nothing,AbstractString}=nothing,
              force::Bool=false,
              url::Union{Nothing,AbstractString}=nothing) -> CompadreDB

Fetch and load a COMPADRE or COMADRE database.

- If `source` is a local file or directory path, loads it directly offline via [`cdb_load`](@ref).
- If `source` is a URL (`http://`, `https://`, or `file://`) or `:compadre`/`:comadre`,
  checks any cached file at `destination` (or in `cache_dir`) unless `force=true`,
  downloads via `Downloads.download` when needed, and parses with [`cdb_load`](@ref).
"""
function MPM.cdb_fetch(source::Union{Symbol,AbstractString}=:compadre;
                       save::Bool=false,
                       destination::Union{Nothing,AbstractString}=nothing,
                       cache_dir::Union{Nothing,AbstractString}=nothing,
                       force::Bool=false,
                       url::Union{Nothing,AbstractString}=nothing)
    if source isa AbstractString
        src = String(source)
        # Local file/directory path — offline load directly
        if isfile(src) || isdir(src)
            cdb = MPM.cdb_load(src)
            if save && destination !== nothing
                MPM.cdb_save(cdb, destination)
            end
            return cdb
        end
        if startswith(src, "file://")
            local_p = src[8:end]
            cdb = MPM.cdb_load(local_p)
            if save && destination !== nothing
                MPM.cdb_save(cdb, destination)
            end
            return cdb
        end
        if startswith(src, "http://") || startswith(src, "https://")
            return _fetch_from_url(src; save=save, destination=destination,
                                   cache_dir=cache_dir, force=force,
                                   default_name=basename(src))
        end
        throw(ArgumentError("Source $(repr(src)) is neither an existing local path nor an http(s)/file URL"))
    end

    source in (:compadre, :comadre) ||
        throw(ArgumentError("db_type must be :compadre or :comadre (or a local path / URL), got :$source"))

    target_url = url !== nothing ? String(url) :
                 (source === :compadre ? COMPADRE_URL : COMADRE_URL)
    default_name = source === :compadre ? "COMPADRE.RData" : "COMADRE.RData"

    # If url is a local path or file:// URL, handle offline cleanly
    if isfile(target_url) || isdir(target_url)
        cdb = MPM.cdb_load(target_url)
        if save && destination !== nothing
            MPM.cdb_save(cdb, destination)
        end
        return cdb
    elseif startswith(target_url, "file://")
        cdb = MPM.cdb_load(target_url[8:end])
        if save && destination !== nothing
            MPM.cdb_save(cdb, destination)
        end
        return cdb
    end

    return _fetch_from_url(target_url; save=save, destination=destination,
                           cache_dir=cache_dir, force=force, default_name=default_name)
end

function _fetch_from_url(target_url::AbstractString;
                         save::Bool=false,
                         destination::Union{Nothing,AbstractString}=nothing,
                         cache_dir::Union{Nothing,AbstractString}=nothing,
                         force::Bool=false,
                         default_name::AbstractString="COMPADRE.RData")
    local_target = if destination !== nothing
        String(destination)
    elseif cache_dir !== nothing
        mkpath(String(cache_dir))
        joinpath(String(cache_dir), String(default_name))
    else
        ext = splitext(String(default_name))[2]
        tempname() * (isempty(ext) ? ".RData" : ext)
    end

    cleanup = (destination === nothing && cache_dir === nothing && !save)

    if !force && isfile(local_target)
        return MPM.cdb_load(local_target)
    end

    dir = dirname(local_target)
    !isempty(dir) && mkpath(dir)

    try
        Downloads.download(String(target_url), local_target)
    catch err
        error("Failed to download COMPADRE/COMADRE database from $target_url: $(sprint(showerror, err)). " *
              "If offline, supply a local file or directory path to `cdb_load(path)` or `cdb_fetch(path)`.")
    end

    try
        return MPM.cdb_load(local_target)
    finally
        if cleanup && isfile(local_target)
            rm(local_target; force=true)
        end
    end
end
