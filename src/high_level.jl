const SNOPT_INF = 1.0e20

function snopt_bound_value(value)
    value = Float64(value)
    value == Inf && return SNOPT_INF
    value == -Inf && return -SNOPT_INF
    return value
end

function reject_nan(vector::Vector{Float64}, name::AbstractString)
    any(isnan, vector) &&
        throw(ArgumentError("$name must not contain NaN"))
    return vector
end

function float_vector(values, name::AbstractString)
    values === nothing && throw(ArgumentError("$name must be provided"))
    values isa Number && throw(ArgumentError("$name must be a vector, not a scalar"))
    vector = collect(values)
    vector isa AbstractVector || throw(ArgumentError("$name must be one-dimensional"))
    return reject_nan(snopt_bound_value.(vector), name)
end

function bound_vector(values, n::Int, default::Float64, name::AbstractString)
    values === nothing && return fill(default, n)
    values isa Number && return reject_nan(fill(snopt_bound_value(values), n), name)
    vector = float_vector(values, name)
    length(vector) == n ||
        throw(ArgumentError("$name must have length $n; got $(length(vector))"))
    return vector
end

function dummy_jacobian_sparsity(n::Int)
    colptr = Int32.(vcat(1, fill(2, n)))
    return SparseMatrixCSC{Float64,Int32}(1, n, colptr, Int32[1], Float64[0.0])
end

function dense_jacobian_sparsity(nc::Int, n::Int)
    colptr = Vector{Int32}(undef, n + 1)
    rowval = Vector{Int32}(undef, nc * n)
    nzval = zeros(Float64, nc * n)
    next = 1
    colptr[1] = Int32(next)
    for j in 1:n
        for i in 1:nc
            rowval[next] = Int32(i)
            next += 1
        end
        colptr[j + 1] = Int32(next)
    end
    return SparseMatrixCSC{Float64,Int32}(nc, n, colptr, rowval, nzval)
end

function jacobian_sparsity32(J::SparseMatrixCSC, nc::Int, n::Int)
    size(J) == (nc, n) ||
        throw(ArgumentError("J must have size ($nc, $n); got $(size(J))"))
    validate_jacobian_storage(J)
    return SparseMatrixCSC{Float64,Int32}(
        nc, n, Int32.(J.colptr), Int32.(J.rowval), Float64.(J.nzval))
end

function prepare_jacobian_sparsity(J, nc::Int, n::Int)
    nc == 0 && return dummy_jacobian_sparsity(n)
    J === nothing && return dense_jacobian_sparsity(nc, n)
    J isa SparseMatrixCSC ||
        throw(ArgumentError("J must be a SparseMatrixCSC Jacobian sparsity pattern"))
    return jacobian_sparsity32(J, nc, n)
end

function prepare_constraint_data(eval_con, eval_jac, lcon, ucon)
    no_bounds = lcon === nothing && ucon === nothing
    no_callbacks = eval_con === nothing && eval_jac === nothing
    no_bounds && no_callbacks && return (0, Float64[], Float64[])
    (lcon === nothing || ucon === nothing) &&
        throw(ArgumentError("both lcon and ucon must be provided for constrained problems"))
    lcon_vector = float_vector(lcon, "lcon")
    ucon_vector = float_vector(ucon, "ucon")
    length(lcon_vector) == length(ucon_vector) ||
        throw(ArgumentError("lcon and ucon must have the same length"))
    all(lcon_vector .<= ucon_vector) ||
        throw(ArgumentError("each lcon bound must be <= its ucon bound"))
    if isempty(lcon_vector)
        no_callbacks ||
            throw(ArgumentError("constraint callbacks were provided, but lcon/ucon are empty"))
        return (0, Float64[], Float64[])
    end
    eval_con === nothing &&
        throw(ArgumentError("eval_con must be provided for constrained problems"))
    eval_jac === nothing &&
        throw(ArgumentError("eval_jac must be provided for constrained problems"))
    return (length(lcon_vector), lcon_vector, ucon_vector)
end

"""
    SnoptResult(problem::Union{SnoptB, SnoptC}; memory = nothing)

Return the result of the last solve of the low-level `problem` as a `SnoptResult`, with
the same fields as the result of [`snopt`](@ref). The arrays are copies.

Call it after [`snoptb!`](@ref), [`snoptc!`](@ref) or [`snopt!`](@ref), before
another solve uses the workspace of `problem`; the workspace can be closed. `memory`
is the [`SnoptMemory`](@ref) from [`snmemb`](@ref); if it is `nothing`, the field
`memory` holds the lengths of the work arrays of the workspace, with `info = 0`.

Throws an `ArgumentError` if `problem` was not solved.
"""
function SnoptResult(prob::Union{SnoptB, SnoptC}; memory::Union{Nothing, SnoptMemory}=nothing)
    lambda_length = prob.n + prob.nc
    length(prob.lambda) >= lambda_length ||
        throw(ArgumentError("the problem holds no result; solve it before SnoptResult(problem)"))
    ws = prob.ws
    used_memory = memory === nothing ? SnoptMemory(0, ws.leniw, ws.lenrw) : memory
    basis = SnoptBasis(copy(prob.hs), prob.nS, prob.n, prob.m_eff)
    return SnoptResult(status_from_code(prob.status), prob.obj_val, prob.x[1:prob.n],
                       prob.lambda[1:lambda_length],
                       ws.num_inf, ws.sum_inf,
                       ws.iterations, ws.major_itns, ws.run_time,
                       used_memory, basis)
end

function preflight_callbacks!(eval_obj, eval_grad,
                              eval_con, eval_jac, x::Vector{Float64},
                              xlow::Vector{Float64}, xupp::Vector{Float64},
                              nc::Int, J::SparseMatrixCSC, callback)
    # SNOPT projects the starting point into the variable bounds before its
    # first evaluation; do the same here so a domain-limited objective is not
    # probed at an out-of-bounds x0 that the solver itself would never visit.
    xcheck = clamp.(x, xlow, xupp)
    f = eval_obj(xcheck)
    if callback !== nothing
        event = (kind = :objective, mode = 0, major_iter = 0, minor_iter = 0,
                 x = copy(xcheck), f = f)
        call_progress(callback, event) ||
            return (status = 71, objective = Float64(f), x = copy(xcheck))
    end
    gcheck = zeros(length(xcheck))
    eval_grad(gcheck, xcheck)
    if nc > 0
        ccheck = zeros(nc)
        eval_con(ccheck, xcheck)
        if callback !== nothing
            event = (kind = :constraint, mode = 0, major_iter = 0, minor_iter = 0,
                     x = copy(xcheck), c = copy(ccheck))
            call_progress(callback, event) ||
                return (status = 71, objective = Float64(f), x = copy(xcheck))
        end
        jcheck = zeros(nnz(J))
        eval_jac(jcheck, xcheck)
    end
    return nothing
end

function preflight_stop_result(stop, n::Int, nc::Int, memory::SnoptMemory)
    return SnoptResult(
        status_from_code(stop.status),
        stop.objective,
        stop.x,
        zeros(n + nc),
        0,
        0.0,
        0,
        0,
        0.0,
        memory,
        SnoptBasis(zeros(Int32, n + max(nc, 1)), 0, n, max(nc, 1))
    )
end

"""
    snopt(eval_obj, eval_grad, x0; lb = nothing, ub = nothing,
          eval_con = nothing, eval_jac = nothing, lcon = nothing, ucon = nothing,
          J = nothing, options = nothing, callback = nothing, snlog = nothing,
          snstop = nothing, printfile = "", summfile = "", start = "Cold",
          basis = nothing, name = "Julia") -> SnoptResult

Minimize `eval_obj(x)` subject to variable bounds and optional nonlinear constraints,
and return a [`SnoptResult`](@ref). `x0` and the bound arrays are not changed. See
[Getting started](@ref).

# Arguments

  - `eval_obj(x)`: return the objective value.
  - `eval_grad(g, x)`: write every entry of the objective gradient into `g`.
  - `x0`: starting point, nonempty and finite, of length `n`.

# Keywords

  - `lb`, `ub`: variable bounds, scalars or vectors of length `n`. `nothing` and
    `±Inf` mean no bound.
  - `eval_con(c, x)`, `eval_jac(vals, x)`: write the `m` constraint values into `c` and
    the Jacobian entries into `vals`, in the order of `J.nzval`.
  - `lcon`, `ucon`: constraint bounds of length `m`; equal values give an equality.
    Give them together with `eval_con` and `eval_jac`.
  - `J`: sparsity pattern of the `m × n` Jacobian, a `SparseMatrixCSC`; `nothing` means
    dense.
  - `options`: vector of `name => value` pairs; see [Set solver options](@ref).
  - `callback`, `snlog`, `snstop`: monitoring functions. A return value of `false`
    from `callback` or `snstop` stops the solve; the return value of `snlog` is
    ignored. See [Monitor and stop a solve](@ref).
  - `start`, `basis`: `"Warm"` with the [`SnoptBasis`](@ref) of an earlier result
    starts from that basis. See [Warm and hot starts](@ref).
  - `printfile`, `summfile`: paths of the SNOPT log and summary; `""` writes no file.
  - `name`: problem name in the SNOPT log, at most 8 bytes.

Throws an `ArgumentError` for invalid input, such as a `NaN` bound, crossed bounds, a
wrong array length, an unknown option or `start = "Hot"`. An error in a user function
is thrown again after the workspace is closed.
"""
function snopt(eval_obj, eval_grad,
               x0::AbstractVector{<:Real};
               lb=nothing, ub=nothing,
               eval_con=nothing, eval_jac=nothing,
               lcon=nothing, ucon=nothing,
               J=nothing,
               options=nothing,
               callback=nothing,
               snlog=nothing,
               snstop=nothing,
               printfile::String = "",
               summfile::String = "",
               start::String = "Cold",
               basis=nothing,
               name::String = "Julia")
    x0_vector = Float64.(collect(x0))
    n = length(x0_vector)
    n > 0 || throw(ArgumentError("x0 must contain at least one variable"))
    all(isfinite, x0_vector) ||
        throw(ArgumentError("x0 must contain only finite values"))
    validate_problem_name(name)
    xlow = bound_vector(lb, n, -SNOPT_INF, "lb")
    xupp = bound_vector(ub, n, SNOPT_INF, "ub")
    all(xlow .<= xupp) ||
        throw(ArgumentError("each lb bound must be <= its ub bound"))
    nc, lcon_vector, ucon_vector =
        prepare_constraint_data(eval_con, eval_jac, lcon, ucon)
    m_eff = nc > 0 ? nc : 1
    J32 = prepare_jacobian_sparsity(J, nc, n)
    neJ = nnz(J32)
    negCon = nc > 0 ? neJ : 0
    nnCon = nc
    nnJac = nc > 0 ? n : 0
    nnObj = n
    # Hold the SNOPT lock across the whole solve, not merely across the
    # individual calls that take it themselves. The workspace-sizing estimate,
    # the workspace, its options, and the solve are one transaction: releasing
    # the lock between them would let another task's `initialize` close this
    # workspace mid-flight.
    hs_start, nS_start = prepare_start_basis(basis, start, n, m_eff)
    return lock(SNOPT_LOCK) do
        snopt_locked(eval_obj, eval_grad, x0_vector, xlow, xupp, nc,
                     lcon_vector, ucon_vector, eval_con, eval_jac, J32, m_eff,
                     neJ, negCon, nnCon, nnObj, nnJac, options, callback, snlog,
                     snstop, printfile, summfile, start, name, n, hs_start,
                     nS_start)
    end
end

# A warm start is only meaningful with the basis SNOPT ended a previous solve
# with; without it SNOPT would restart from a zeroed basis, which is a cold
# start wearing a different name.
function prepare_start_basis(basis, start::AbstractString, n::Int, m_eff::Int)
    start_mode_code(start)
    key = lowercase(strip(start))
    if key == "cold"
        basis === nothing ||
            throw(ArgumentError("basis is only meaningful with start = \"Warm\""))
        return zeros(Int32, n + m_eff), 0
    end
    # SNOPT's Hot start reuses the LU factors and reduced-Hessian state living
    # inside the workspace of the previous solve. The high-level entry point
    # builds a fresh workspace per call, so that state never exists here and
    # SNOPT reads uninitialized memory (observed as a segfault in lu6sol/lu6u).
    # Hot starts are only possible at the low-level interface, reusing the same
    # workspace across solves.
    key == "hot" &&
        throw(ArgumentError("start = \"Hot\" is not supported by the high-level " *
                            "snopt: each call uses a fresh workspace, and SNOPT's " *
                            "hot start needs factorization state from the previous " *
                            "solve's workspace. Use start = \"Warm\" with a basis, " *
                            "or drive the low-level interface with one workspace."))
    basis === nothing &&
        throw(ArgumentError("start = $(repr(start)) requires `basis` from a previous SnoptResult"))
    basis isa SnoptBasis ||
        throw(ArgumentError("basis must be a SnoptBasis; got $(typeof(basis))"))
    basis.n == n ||
        throw(ArgumentError("basis was built for n = $(basis.n); this problem has n = $n"))
    basis.m == m_eff ||
        throw(ArgumentError("basis was built for m = $(basis.m); this problem has m = $m_eff"))
    length(basis.hs) == n + m_eff ||
        throw(ArgumentError("basis hs must have length n + m = $(n + m_eff); " *
                            "got $(length(basis.hs))"))
    all(state -> 0 <= state <= 3, basis.hs) ||
        throw(ArgumentError("warm-start basis hs entries must be SNOPT states between 0 and 3"))
    superbasics = count(==(Int32(2)), basis.hs)
    basis.nS == superbasics ||
        throw(ArgumentError("basis nS must equal the number of superbasic hs entries; " *
                            "got nS = $(basis.nS) and $superbasics superbasic entries"))
    return copy(basis.hs), basis.nS
end

function snopt_locked(eval_obj, eval_grad, x0_vector, xlow, xupp, nc,
                      lcon_vector, ucon_vector, eval_con, eval_jac, J32, m_eff,
                      neJ, negCon, nnCon, nnObj, nnJac, options, callback, snlog,
                      snstop, printfile, summfile, start, name, n, hs_start,
                      nS_start)
    memory = check_memory_estimate(
        snmemb(m_eff, n, neJ, negCon, nnCon, nnObj, nnJac;
               options, printfile, summfile))
    preflight_stop = preflight_callbacks!(
        eval_obj, eval_grad, eval_con, eval_jac, x0_vector, xlow, xupp,
        nc, J32, callback)
    preflight_stop !== nothing &&
        return preflight_stop_result(preflight_stop, n, nc, memory)
    ws = initialize(printfile, summfile, memory.miniw, memory.minrw)
    try
        apply_options!(ws, options)
        objfun = make_objfun(eval_obj, eval_grad, ws.iw; callback)
        confun = nc > 0 ? make_confun(eval_con, eval_jac, J32, ws.iw; callback) :
                          make_dummy_confun()
        x = [x0_vector; zeros(m_eff)]
        bl = [xlow; nc > 0 ? lcon_vector : [-SNOPT_INF]]
        bu = [xupp; nc > 0 ? ucon_vector : [SNOPT_INF]]
        prob = SnoptB(ws, n, nc, m_eff, n, x, bl, bu, hs_start, J32,
                      0.0, 0, Float64[], objfun, confun, nS_start)
        snoptb!(prob; start, name, snlog, snstop)
        return SnoptResult(prob; memory)
    finally
        free!(ws)
    end
end
