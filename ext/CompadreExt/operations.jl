"""
COMPADRE database operations: `cdb_subset`, `cdb_rbind`, `cdb_flatten`, `cdb_collapse`.
"""

# ------------------------------------------------------------------------------
# cdb_subset
# ------------------------------------------------------------------------------

"""
    cdb_subset(cdb::CompadreDB, mask::AbstractVector{Bool}) -> CompadreDB
    cdb_subset(cdb::CompadreDB, indices::AbstractVector{<:Integer}) -> CompadreDB
    cdb_subset(cdb::CompadreDB, predicate::Function) -> CompadreDB
    cdb_subset(cdb::CompadreDB, pairs::Pair...) -> CompadreDB

Filter rows of a [`CompadreDB`](@ref).

When `predicate` is a function, it may operate either on the whole database /
metadata table (returning a `BitVector`/`Vector{Bool}`, e.g.
`db -> db.OrganismType .== "Tree"`) or row-by-row (returning a `Bool`, e.g.
`row -> row.OrganismType == "Tree"`).
"""
function MPM.cdb_subset(cdb::CompadreDB, mask::AbstractVector{Bool})
    length(mask) == nrow(cdb) ||
        throw(DimensionMismatch("mask length ($(length(mask))) must match nrow(cdb) ($(nrow(cdb)))"))
    return CompadreDB(
        getfield(cdb, :data)[mask, :], getfield(cdb, :version),
        getfield(cdb, :db_type)
    )
end

function MPM.cdb_subset(cdb::CompadreDB, indices::AbstractVector{<:Integer})
    return CompadreDB(
        getfield(cdb, :data)[indices, :], getfield(cdb, :version),
        getfield(cdb, :db_type)
    )
end

function MPM.cdb_subset(cdb::CompadreDB, f::Function)
    df = getfield(cdb, :data)
    # First try table-level predicate: f(df) -> AbstractVector{Bool} (supports missing via coalesce)
    try
        res = f(df)
        if res isa AbstractVector && length(res) == nrow(df)
            mask = BitVector(coalesce(x, false) for x in res)
            return MPM.cdb_subset(cdb, mask)
        end
    catch
        # Fall back to row-wise predicate
    end
    mask = BitVector(coalesce(f(row), false) for row in eachrow(df))
    return MPM.cdb_subset(cdb, mask)
end

function MPM.cdb_subset(cdb::CompadreDB, conds::Pair...)
    df = getfield(cdb, :data)
    mask = trues(nrow(df))
    for (col, pred) in conds
        vals = df[!, Symbol(col)]
        if pred isa Function
            for i in eachindex(vals)
                mask[i] &= coalesce(pred(vals[i]), false)
            end
        else
            for i in eachindex(vals)
                mask[i] &= coalesce(vals[i] == pred, false)
            end
        end
    end
    return MPM.cdb_subset(cdb, mask)
end

# ------------------------------------------------------------------------------
# cdb_rbind
# ------------------------------------------------------------------------------

"""
    cdb_rbind(cdbs::CompadreDB...) -> CompadreDB

Row-bind two or more [`CompadreDB`](@ref) objects into a single database,
taking the union of metadata columns (filling missing values with `missing`).
"""
function MPM.cdb_rbind(cdb1::CompadreDB, rest::CompadreDB...)
    all_cdbs = (cdb1, rest...)
    dfs = [getfield(c, :data) for c in all_cdbs]
    combined = vcat(dfs...; cols = :union)
    vers = unique(getfield(c, :version) for c in all_cdbs)
    ver = length(vers) == 1 ? vers[1] : join(vers, "+")
    types = unique(getfield(c, :db_type) for c in all_cdbs)
    db_type = length(types) == 1 ? types[1] : :merged
    return CompadreDB(combined, ver, db_type)
end

# ------------------------------------------------------------------------------
# cdb_flatten
# ------------------------------------------------------------------------------

function _matrix_to_flat_string(M::AbstractMatrix)
    nr, nc = size(M)
    row_strs = Vector{String}(undef, nr)
    for i in 1:nr
        row_strs[i] = join(
            [isnan(M[i, j]) ? "NaN" : string(Float64(M[i, j])) for j in 1:nc],
            " "
        )
    end
    return "[" * join(row_strs, "; ") * "]"
end

function _flat_string_to_matrix(s::AbstractString)
    str = strip(String(s))
    isempty(str) && return zeros(Float64, 0, 0)
    if startswith(str, "[") && endswith(str, "]")
        str = strip(str[2:(end - 1)])
    end
    isempty(str) && return zeros(Float64, 0, 0)
    row_parts = split(str, ';')
    rows = Vector{Vector{Float64}}()
    for rp in row_parts
        toks = split(strip(rp))
        isempty(toks) && continue
        push!(
            rows,
            [
                tok == "NaN" || tok == "NA" || tok == "missing" ? NaN : parse(Float64, tok)
                    for tok in toks
            ]
        )
    end
    nr = length(rows)
    nc = isempty(rows) ? 0 : length(rows[1])
    M = Matrix{Float64}(undef, nr, nc)
    for i in 1:nr, j in 1:nc
        M[i, j] = rows[i][j]
    end
    return M
end

function _stage_classes_to_flat_strings(stages::Vector{MPM.StageClass})
    if isempty(stages)
        return ("", "", "")
    end
    org = join([_stage_class_type_str(s.organized) for s in stages], "|")
    auth = join([s.author for s in stages], "|")
    num = join([string(s.number) for s in stages], "|")
    return (org, auth, num)
end

function _flat_strings_to_stage_classes(org_s, auth_s, num_s)
    if ismissing(org_s) || isempty(strip(string(org_s)))
        return MPM.StageClass[]
    end
    orgs = split(string(org_s), '|')
    auths = (ismissing(auth_s) || isempty(strip(string(auth_s)))) ?
        fill("", length(orgs)) : split(string(auth_s), '|')
    nums = (ismissing(num_s) || isempty(strip(string(num_s)))) ?
        [string(i) for i in 1:length(orgs)] : split(string(num_s), '|')
    n = length(orgs)
    out = Vector{MPM.StageClass}(undef, n)
    for i in 1:n
        a = i <= length(auths) ? String(auths[i]) : ""
        k = i <= length(nums) ? parse(Int, strip(nums[i])) : i
        out[i] = MPM.StageClass(_parse_stage_class_type(orgs[i]), a, k)
    end
    return out
end

"""
    cdb_flatten(cdb::CompadreDB) -> DataFrame

Flatten a [`CompadreDB`](@ref) into a plain tabular `DataFrame` suitable for
CSV export, replacing the `:mat` column with string-serialized `:matA`, `:matU`,
`:matF`, `:matC`, `:matrixClassOrganized`, `:matrixClassAuthor`, and
`:matrixClassNumber` columns.
"""
function MPM.cdb_flatten(cdb::CompadreDB)
    meta = MPM.cdb_metadata(cdb)
    mats = CompadreMat[_as_compadre_mat(m) for m in cdb.data.mat]
    n = length(mats)

    matA_s = Vector{String}(undef, n)
    matU_s = Vector{String}(undef, n)
    matF_s = Vector{String}(undef, n)
    matC_s = Vector{String}(undef, n)
    org_s = Vector{String}(undef, n)
    auth_s = Vector{String}(undef, n)
    num_s = Vector{String}(undef, n)

    for i in 1:n
        cm = mats[i]
        matA_s[i] = _matrix_to_flat_string(cm.matA)
        matU_s[i] = _matrix_to_flat_string(cm.matU)
        matF_s[i] = _matrix_to_flat_string(cm.matF)
        matC_s[i] = _matrix_to_flat_string(cm.matC)
        org_s[i], auth_s[i], num_s[i] = _stage_classes_to_flat_strings(cm.matrixClass)
    end

    meta.matA = matA_s
    meta.matU = matU_s
    meta.matF = matF_s
    meta.matC = matC_s
    meta.matrixClassOrganized = org_s
    meta.matrixClassAuthor = auth_s
    meta.matrixClassNumber = num_s
    return meta
end

# ------------------------------------------------------------------------------
# cdb_collapse
# ------------------------------------------------------------------------------

function _collapse_stage_classes(
        stages::Vector{MPM.StageClass},
        collapse::AbstractVector{<:AbstractVector{<:Integer}}
    )
    isempty(stages) && return MPM.StageClass[]
    out = Vector{MPM.StageClass}(undef, length(collapse))
    for (k, grp) in enumerate(collapse)
        first_s = stages[grp[1]]
        author = join(
            [
                stages[i].author
                    for i in grp if i <= length(stages) && !isempty(stages[i].author)
            ],
            "+"
        )
        out[k] = MPM.StageClass(first_s.organized, isempty(author) ? "stage_$k" : author, k)
    end
    return out
end

"""
    cdb_collapse(cdb::CompadreDB, collapse::AbstractVector{<:AbstractVector{<:Integer}}) -> CompadreDB
    cdb_collapse(cdb::CompadreDB, collapse_fn::Function) -> CompadreDB
    cdb_collapse(cdb::CompadreDB, columns::Union{Symbol,AbstractString,AbstractVector}) -> CompadreDB

Collapse either stages within each MPM or rows across matching metadata columns:

- Given a stage grouping `collapse` (e.g. `[[1, 2], [3]]`) or a per-row function
  `collapse_fn(cm) -> Vector{Vector{Int}}`, collapses the stages of every MPM in
  `cdb` using [`mpm_collapse`](@ref).
- Given metadata column name(s) `columns` (e.g. `:SpeciesAuthor` or
  `[:SpeciesAuthor, :MatrixPopulation]`), groups rows sharing identical values
  in `columns` and computes the elementwise mean matrix (`mpm_mean`) for each
  group (matching `Rcompadre::cdb_collapse`).
"""
function MPM.cdb_collapse(
        cdb::CompadreDB,
        collapse::AbstractVector{<:AbstractVector{<:Integer}}
    )
    return MPM.cdb_collapse(cdb, _ -> collapse)
end

function MPM.cdb_collapse(cdb::CompadreDB, collapse_fn::Function)
    df = copy(getfield(cdb, :data))
    old_mats = CompadreMat[_as_compadre_mat(m) for m in df.mat]
    n = length(old_mats)
    new_mats = Vector{CompadreMat{Float64}}(undef, n)
    new_dims = Vector{Int}(undef, n)

    for i in 1:n
        cm = old_mats[i]
        grp = collapse_fn(cm)
        mpm_c = MPM.mpm_collapse(cm.matU, cm.matF, grp; matC = cm.matC)
        new_sc = _collapse_stage_classes(cm.matrixClass, grp)
        new_mats[i] = CompadreMat(mpm_c.A, mpm_c.U, mpm_c.F, mpm_c.C, new_sc)
        new_dims[i] = size(mpm_c.A, 1)
    end

    df.mat = new_mats
    df.MatrixDimension = new_dims
    return CompadreDB(df, getfield(cdb, :version), getfield(cdb, :db_type))
end

function MPM.cdb_collapse(cdb::CompadreDB, column::Union{Symbol, AbstractString})
    return MPM.cdb_collapse(cdb, [Symbol(column)])
end

function MPM.cdb_collapse(
        cdb::CompadreDB,
        columns::AbstractVector{<:Union{Symbol, AbstractString}}
    )
    cols = Symbol.(columns)
    df = getfield(cdb, :data)
    for c in cols
        String(c) in names(df) ||
            throw(ArgumentError("Column :$c not found in CompadreDB"))
    end

    meta_cols = [Symbol(nm) for nm in names(df) if nm != "mat"]
    grouped = groupby(df, cols)

    out_cols = Dict{Symbol, Vector{Any}}(c => Any[] for c in meta_cols)
    out_mats = CompadreMat{Float64}[]

    for sub in grouped
        sub_mats = CompadreMat[_as_compadre_mat(m) for m in sub.mat]
        push!(out_mats, MPM.mpm_mean(sub_mats))
        for c in meta_cols
            if c in cols
                push!(out_cols[c], sub[1, c])
            elseif c === :MatrixDimension
                push!(out_cols[c], size(out_mats[end].matA, 1))
            else
                uvals = unique(skipmissing(sub[!, c]))
                if length(uvals) == 1
                    push!(out_cols[c], first(uvals))
                elseif isempty(uvals)
                    push!(out_cols[c], missing)
                else
                    push!(out_cols[c], sub[1, c])
                end
            end
        end
    end

    out_df = DataFrame()
    for c in meta_cols
        out_df[!, c] = identity.(out_cols[c])
    end
    out_df.mat = out_mats
    return CompadreDB(out_df, getfield(cdb, :version), getfield(cdb, :db_type))
end
