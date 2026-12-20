"""
    snopt_no_progress(event) -> true

Return `true` for every event, so the solve never stops.

Pass it as `callback` or `snstop` where a function that never stops the solve is
needed. The default value `nothing` of these keywords has the same effect and is
faster, because SNOPT.jl then does not create the event.
"""
snopt_no_progress(event) = true

workspace_value(ws_iw::Vector{Int32}, index::Int) =
    length(ws_iw) >= index ? max(Int(ws_iw[index]), 0) : 0

function progress_iters(ws_iw::Vector{Int32})
    return (workspace_value(ws_iw, IW_MAJOR_ITNS),
            workspace_value(ws_iw, IW_MINOR_ITNS))
end

call_progress(::Nothing, event) = true

call_progress(callback, event) = callback(event) !== false

legacy_progress_callback(log_fn::Function) =
    event -> event.kind === :objective ? log_fn(event.major_iter, event.x, event.f) : true

copy_cdouble_vector(ptr::Ptr{Cdouble}, len::Integer) =
    len <= 0 ? Float64[] : copy(unsafe_wrap(Array, ptr, Int(len)))

copy_cint32_vector(ptr::Ptr{Cint}, len::Integer) =
    len <= 0 ? Int32[] : copy(unsafe_wrap(Array, ptr, Int(len)))

# Closures record user errors; trampolines also catch callback dispatch errors.
# Both layers rethrow after ccall. Exceptions must never unwind through Fortran.
mutable struct SnoptCallbackState
    exception::Any
end

SnoptCallbackState() = SnoptCallbackState(nothing)

struct StatefulCallback{F} <: Function
    f::F
    state::SnoptCallbackState
end

(callback::StatefulCallback)(args...) = callback.f(args...)

function register_callback_state!(callback, state::SnoptCallbackState)
    return StatefulCallback(callback, state)
end

callback_state(callback::StatefulCallback) = callback.state
callback_state(_) = nothing

function record_callback_exception!(state::SnoptCallbackState, err)
    state.exception === nothing && (state.exception = err)
    return nothing
end

function reset_callback_exception!(callbacks...)
    for callback in callbacks
        state = callback_state(callback)
        state !== nothing && (state.exception = nothing)
    end
    return nothing
end

function rethrow_callback_exception!(callbacks...)
    for callback in callbacks
        state = callback_state(callback)
        if state !== nothing && state.exception !== nothing
            err = state.exception
            state.exception = nothing
            throw(err)
        end
    end
    return nothing
end

abstract type AbstractActiveSnoptCallbacks end

mutable struct ActiveSnoptACallbacks <: AbstractActiveSnoptCallbacks
    usrfun::Any
    snlog::Any
    snstop::Any
    exception::Any
end
ActiveSnoptACallbacks(usrfun; snlog=nothing, snstop=nothing) =
    ActiveSnoptACallbacks(usrfun, snlog, snstop, nothing)

mutable struct ActiveSnoptBCallbacks <: AbstractActiveSnoptCallbacks
    confun::Any
    objfun::Any
    snlog::Any
    snstop::Any
    exception::Any
end
ActiveSnoptBCallbacks(confun, objfun; snlog=nothing, snstop=nothing) =
    ActiveSnoptBCallbacks(confun, objfun, snlog, snstop, nothing)

mutable struct ActiveSnoptCCallbacks <: AbstractActiveSnoptCallbacks
    usrfun::Any
    snlog::Any
    snstop::Any
    exception::Any
end
ActiveSnoptCCallbacks(usrfun; snlog=nothing, snstop=nothing) =
    ActiveSnoptCCallbacks(usrfun, snlog, snstop, nothing)

mutable struct ActiveSnoptCallbackRegistry
    next_id::Int32
    callbacks::Dict{Int32,AbstractActiveSnoptCallbacks}
    lock::ReentrantLock
end

const ACTIVE_SNOPT_CALLBACKS = ActiveSnoptCallbackRegistry(
    Int32(0), Dict{Int32,AbstractActiveSnoptCallbacks}(), ReentrantLock())

function next_active_callback_id!(registry::ActiveSnoptCallbackRegistry)
    attempts = 0
    id = registry.next_id
    while attempts < typemax(Int32)
        id = id == typemax(Int32) ? Int32(1) : id + Int32(1)
        if !haskey(registry.callbacks, id)
            registry.next_id = id
            return id
        end
        attempts += 1
    end
    error("SNOPT active callback registry exhausted Int32 ids")
end

function register_active_snopt_callbacks!(callbacks::AbstractActiveSnoptCallbacks)
    registry = ACTIVE_SNOPT_CALLBACKS
    lock(registry.lock)
    try
        id = next_active_callback_id!(registry)
        registry.callbacks[id] = callbacks
        return id
    finally
        unlock(registry.lock)
    end
end

function unregister_active_snopt_callbacks!(id::Int32)
    registry = ACTIVE_SNOPT_CALLBACKS
    lock(registry.lock)
    try
        delete!(registry.callbacks, id)
    finally
        unlock(registry.lock)
    end
    return nothing
end

function active_snopt_callback_count()
    registry = ACTIVE_SNOPT_CALLBACKS
    lock(registry.lock)
    try
        return length(registry.callbacks)
    finally
        unlock(registry.lock)
    end
end

function with_active_snopt_callbacks(f::Function, ws::SnoptWorkspace,
                                     callbacks::AbstractActiveSnoptCallbacks)
    return lock(SNOPT_LOCK) do
        require_idle_snopt("snopt!")
        old_iu = ws.iu
        old_leniu = ws.leniu
        callback_id = register_active_snopt_callbacks!(callbacks)
        ws.iu = Int32[callback_id]
        ws.leniu = 1
        _SNOPT_SOLVE_ACTIVE[] = true
        try
            return f()
        finally
            _SNOPT_SOLVE_ACTIVE[] = false
            unregister_active_snopt_callbacks!(callback_id)
            ws.iu = old_iu
            ws.leniu = old_leniu
        end
    end
end

function active_callback_id(iu_::Ptr{Cint}, leniu_::Ptr{Cint})
    leniu = Int(unsafe_load(leniu_))
    leniu >= 1 || error("SNOPT callback user integer workspace has no active callback id")
    id = Int32(unsafe_load(iu_))
    id > 0 || error("SNOPT callback user integer workspace has invalid callback id $id")
    return id
end

function active_snopt_callbacks(iu_::Ptr{Cint}, leniu_::Ptr{Cint})
    id = active_callback_id(iu_, leniu_)
    registry = ACTIVE_SNOPT_CALLBACKS
    lock(registry.lock)
    try
        callbacks = get(registry.callbacks, id, nothing)
        callbacks === nothing &&
            error("SNOPT callback registry has no active state for id $id")
        return callbacks
    finally
        unlock(registry.lock)
    end
end

function active_snopta_callbacks(iu_::Ptr{Cint}, leniu_::Ptr{Cint})
    callbacks = active_snopt_callbacks(iu_, leniu_)
    callbacks isa ActiveSnoptACallbacks ||
        error("SNOPT callback registry state mismatch for SnoptA callback")
    return callbacks
end

function active_snoptb_callbacks(iu_::Ptr{Cint}, leniu_::Ptr{Cint})
    callbacks = active_snopt_callbacks(iu_, leniu_)
    callbacks isa ActiveSnoptBCallbacks ||
        error("SNOPT callback registry state mismatch for SnoptB callback")
    return callbacks
end

function active_snoptc_callbacks(iu_::Ptr{Cint}, leniu_::Ptr{Cint})
    callbacks = active_snopt_callbacks(iu_, leniu_)
    callbacks isa ActiveSnoptCCallbacks ||
        error("SNOPT callback registry state mismatch for SnoptC callback")
    return callbacks
end

function record_active_callback_exception!(callbacks::ActiveSnoptACallbacks, err)
    callbacks.exception === nothing && (callbacks.exception = err)
    return nothing
end
function record_active_callback_exception!(callbacks::ActiveSnoptBCallbacks, err)
    callbacks.exception === nothing && (callbacks.exception = err)
    return nothing
end
function record_active_callback_exception!(callbacks::ActiveSnoptCCallbacks, err)
    callbacks.exception === nothing && (callbacks.exception = err)
    return nothing
end

function rethrow_active_callback_exception!(callbacks::AbstractActiveSnoptCallbacks)
    if callbacks.exception !== nothing
        err = callbacks.exception
        callbacks.exception = nothing
        throw(err)
    end
    return nothing
end

function snopta_usrfun_trampoline(
    status_::Ptr{Cint}, n_::Ptr{Cint}, x_::Ptr{Cdouble},
    needF_::Ptr{Cint}, neF_::Ptr{Cint}, F_::Ptr{Cdouble},
    needG_::Ptr{Cint}, neG_::Ptr{Cint}, G_::Ptr{Cdouble},
    cu_::Ptr{UInt8}, lencu_::Ptr{Cint}, iu_::Ptr{Cint}, leniu_::Ptr{Cint},
    ru_::Ptr{Cdouble}, lenru_::Ptr{Cint})::Cvoid
    callbacks = nothing
    try
        callbacks = active_snopta_callbacks(iu_, leniu_)
        callbacks.usrfun(status_, n_, x_, needF_, neF_, F_, needG_, neG_, G_,
                         cu_, lencu_, iu_, leniu_, ru_, lenru_)
    catch err
        callbacks !== nothing && record_active_callback_exception!(callbacks, err)
        unsafe_store!(status_, Cint(-2))
    end
    return
end

function snoptb_objfun_trampoline(
    mode_::Ptr{Cint}, nnobj_::Ptr{Cint}, x_::Ptr{Cdouble},
    f_::Ptr{Cdouble}, g_::Ptr{Cdouble}, nstate_::Ptr{Cint},
    cu_::Ptr{UInt8}, lencu_::Ptr{Cint}, iu_::Ptr{Cint}, leniu_::Ptr{Cint},
    ru_::Ptr{Cdouble}, lenru_::Ptr{Cint})::Cvoid
    callbacks = nothing
    try
        callbacks = active_snoptb_callbacks(iu_, leniu_)
        callbacks.objfun(mode_, nnobj_, x_, f_, g_, nstate_,
                         cu_, lencu_, iu_, leniu_, ru_, lenru_)
    catch err
        callbacks !== nothing && record_active_callback_exception!(callbacks, err)
        unsafe_store!(mode_, Cint(-2))
    end
    return
end

function snoptb_confun_trampoline(
    mode_::Ptr{Cint}, nncon_::Ptr{Cint}, nnjac_::Ptr{Cint},
    nstate_::Ptr{Cint}, x_::Ptr{Cdouble}, c_::Ptr{Cdouble},
    J_::Ptr{Cdouble}, needc_::Ptr{Cint},
    cu_::Ptr{UInt8}, lencu_::Ptr{Cint}, iu_::Ptr{Cint}, leniu_::Ptr{Cint},
    ru_::Ptr{Cdouble}, lenru_::Ptr{Cint})::Cvoid
    callbacks = nothing
    try
        callbacks = active_snoptb_callbacks(iu_, leniu_)
        callbacks.confun(mode_, nncon_, nnjac_, nstate_, x_, c_, J_, needc_,
                         cu_, lencu_, iu_, leniu_, ru_, lenru_)
    catch err
        callbacks !== nothing && record_active_callback_exception!(callbacks, err)
        unsafe_store!(mode_, Cint(-2))
    end
    return
end

function snoptc_usrfun_trampoline(
    mode_::Ptr{Cint}, nnobj_::Ptr{Cint}, nncon_::Ptr{Cint},
    nnjac_::Ptr{Cint}, nnL_::Ptr{Cint}, negcon_::Ptr{Cint},
    x_::Ptr{Cdouble}, fobj_::Ptr{Cdouble}, gobj_::Ptr{Cdouble},
    fcon_::Ptr{Cdouble}, gcon_::Ptr{Cdouble}, status_::Ptr{Cint},
    cu_::Ptr{UInt8}, lencu_::Ptr{Cint}, iu_::Ptr{Cint}, leniu_::Ptr{Cint},
    ru_::Ptr{Cdouble}, lenru_::Ptr{Cint})::Cvoid
    callbacks = nothing
    try
        callbacks = active_snoptc_callbacks(iu_, leniu_)
        callbacks.usrfun(mode_, nnobj_, nncon_, nnjac_, nnL_, negcon_,
                         x_, fobj_, gobj_, fcon_, gcon_, status_,
                         cu_, lencu_, iu_, leniu_, ru_, lenru_)
    catch err
        callbacks !== nothing && record_active_callback_exception!(callbacks, err)
        unsafe_store!(mode_, Cint(-2))
    end
    return
end

function snopt_snlog_trampoline(
    iAbort_::Ptr{Cint}, KTcond_::Ptr{Cint},
    MjrPrt_::Ptr{Cint}, minimz_::Ptr{Cint},
    n_::Ptr{Cint}, nb_::Ptr{Cint}, nnCon0_::Ptr{Cint},
    nnObj_::Ptr{Cint}, nS_::Ptr{Cint},
    itn_::Ptr{Cint}, nMajor_::Ptr{Cint},
    nMinor_::Ptr{Cint}, nSwap_::Ptr{Cint},
    condHz_::Ptr{Cdouble}, iObj_::Ptr{Cint},
    sclObj_::Ptr{Cdouble}, ObjAdd_::Ptr{Cdouble},
    fObj_::Ptr{Cdouble}, fMrt_::Ptr{Cdouble},
    PenNrm_::Ptr{Cdouble}, step_::Ptr{Cdouble},
    prInf_::Ptr{Cdouble}, duInf_::Ptr{Cdouble},
    vimax_::Ptr{Cdouble}, virel_::Ptr{Cdouble},
    hs_::Ptr{Cint}, ne_::Ptr{Cint},
    nlocJ_::Ptr{Cint}, locJ_::Ptr{Cint},
    indJ_::Ptr{Cint}, Jcol_::Ptr{Cdouble},
    Ascale_::Ptr{Cdouble}, bl_::Ptr{Cdouble},
    bu_::Ptr{Cdouble}, Fx_::Ptr{Cdouble},
    fCon_::Ptr{Cdouble}, yCon_::Ptr{Cdouble},
    x_::Ptr{Cdouble}, cu_::Ptr{UInt8},
    lencu_::Ptr{Cint}, iu_::Ptr{Cint},
    leniu_::Ptr{Cint}, ru_::Ptr{Cdouble},
    lenru_::Ptr{Cint}, cw_::Ptr{UInt8},
    lencw_::Ptr{Cint}, iw_::Ptr{Cint},
    leniw_::Ptr{Cint}, rw_::Ptr{Cdouble},
    lenrw_::Ptr{Cint})::Cvoid
    callbacks = nothing
    try
        callbacks = active_snopt_callbacks(iu_, leniu_)
        snlog = callbacks.snlog
        snlog === nothing && error("SNOPT snLog callback invoked without active snLog state")
        snlog(iAbort_, KTcond_, MjrPrt_, minimz_, n_, nb_, nnCon0_, nnObj_,
              nS_, itn_, nMajor_, nMinor_, nSwap_, condHz_, iObj_, sclObj_,
              ObjAdd_, fObj_, fMrt_, PenNrm_, step_, prInf_, duInf_, vimax_,
              virel_, hs_, ne_, nlocJ_, locJ_, indJ_, Jcol_, Ascale_, bl_,
              bu_, Fx_, fCon_, yCon_, x_, cu_, lencu_, iu_, leniu_, ru_,
              lenru_, cw_, lencw_, iw_, leniw_, rw_, lenrw_)
    catch err
        callbacks !== nothing && record_active_callback_exception!(callbacks, err)
        unsafe_store!(iAbort_, Cint(1))
    end
    return
end

# snSTOP carries the same leading arguments as snLog plus the extra dimensions
# (m, maxS, nnCon, nnObj0, negCon) and the extra vectors (gCon, gObj, pi, rc, rg)
# that snLog does not receive. Argument order follows SNOPT 7.7's snKer* call
# sites; `test/snopt_tests.jl` cross-checks the scalars against the snLog event
# of the same major iteration, which is what pins the layout down.
function snopt_snstop_trampoline(
    iAbort_::Ptr{Cint}, KTcond_::Ptr{Cint},
    MjrPrt_::Ptr{Cint}, minimz_::Ptr{Cint},
    m_::Ptr{Cint}, maxS_::Ptr{Cint},
    n_::Ptr{Cint}, nb_::Ptr{Cint},
    nnCon0_::Ptr{Cint}, nnCon_::Ptr{Cint},
    nnObj0_::Ptr{Cint}, nnObj_::Ptr{Cint}, nS_::Ptr{Cint},
    itn_::Ptr{Cint}, nMajor_::Ptr{Cint},
    nMinor_::Ptr{Cint}, nSwap_::Ptr{Cint},
    condHz_::Ptr{Cdouble}, iObj_::Ptr{Cint},
    sclObj_::Ptr{Cdouble}, ObjAdd_::Ptr{Cdouble},
    fObj_::Ptr{Cdouble}, fMrt_::Ptr{Cdouble},
    PenNrm_::Ptr{Cdouble}, step_::Ptr{Cdouble},
    prInf_::Ptr{Cdouble}, duInf_::Ptr{Cdouble},
    vimax_::Ptr{Cdouble}, virel_::Ptr{Cdouble},
    hs_::Ptr{Cint}, ne_::Ptr{Cint},
    nlocJ_::Ptr{Cint}, locJ_::Ptr{Cint},
    indJ_::Ptr{Cint}, Jcol_::Ptr{Cdouble},
    negCon_::Ptr{Cint},
    Ascale_::Ptr{Cdouble}, bl_::Ptr{Cdouble},
    bu_::Ptr{Cdouble}, Fx_::Ptr{Cdouble},
    fCon_::Ptr{Cdouble},
    gCon_::Ptr{Cdouble}, gObj_::Ptr{Cdouble},
    yCon_::Ptr{Cdouble}, pi_::Ptr{Cdouble},
    rc_::Ptr{Cdouble}, rg_::Ptr{Cdouble},
    x_::Ptr{Cdouble}, cu_::Ptr{UInt8},
    lencu_::Ptr{Cint}, iu_::Ptr{Cint},
    leniu_::Ptr{Cint}, ru_::Ptr{Cdouble},
    lenru_::Ptr{Cint}, cw_::Ptr{UInt8},
    lencw_::Ptr{Cint}, iw_::Ptr{Cint},
    leniw_::Ptr{Cint}, rw_::Ptr{Cdouble},
    lenrw_::Ptr{Cint})::Cvoid
    callbacks = nothing
    try
        callbacks = active_snopt_callbacks(iu_, leniu_)
        snstop = callbacks.snstop
        snstop === nothing && error("SNOPT snSTOP callback invoked without active snSTOP state")
        snstop(iAbort_, KTcond_, MjrPrt_, minimz_, m_, maxS_, n_, nb_, nnCon0_,
               nnCon_, nnObj0_, nnObj_, nS_, itn_, nMajor_, nMinor_, nSwap_,
               condHz_, iObj_, sclObj_, ObjAdd_, fObj_, fMrt_, PenNrm_, step_,
               prInf_, duInf_, vimax_, virel_, hs_, ne_, nlocJ_, locJ_, indJ_,
               Jcol_, negCon_, Ascale_, bl_, bu_, Fx_, fCon_, gCon_, gObj_,
               yCon_, pi_, rc_, rg_, x_, cu_, lencu_, iu_, leniu_, ru_, lenru_, cw_,
               lencw_, iw_, leniw_, rw_, lenrw_)
    catch err
        callbacks !== nothing && record_active_callback_exception!(callbacks, err)
        unsafe_store!(iAbort_, Cint(1))
    end
    return
end

const SNOPTA_CALLBACK_PTR = Ref{Ptr{Cvoid}}(C_NULL)
const SNOPTB_OBJ_CALLBACK_PTR = Ref{Ptr{Cvoid}}(C_NULL)
const SNOPTB_CON_CALLBACK_PTR = Ref{Ptr{Cvoid}}(C_NULL)
const SNOPTC_CALLBACK_PTR = Ref{Ptr{Cvoid}}(C_NULL)
const SNOPT_SNLOG_CALLBACK_PTR = Ref{Ptr{Cvoid}}(C_NULL)
const SNOPT_SNSTOP_CALLBACK_PTR = Ref{Ptr{Cvoid}}(C_NULL)

function init_callback_pointers!()
    SNOPTA_CALLBACK_PTR[] = @cfunction(snopta_usrfun_trampoline, Cvoid,
        (Ptr{Cint}, Ptr{Cint}, Ptr{Cdouble},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cdouble},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cdouble},
         Ptr{UInt8}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cint}))

    SNOPTB_OBJ_CALLBACK_PTR[] = @cfunction(snoptb_objfun_trampoline, Cvoid,
        (Ptr{Cint}, Ptr{Cint}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint},
         Ptr{UInt8}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cint}))

    SNOPTB_CON_CALLBACK_PTR[] = @cfunction(snoptb_confun_trampoline, Cvoid,
        (Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint},
         Ptr{UInt8}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cint}))

    SNOPTC_CALLBACK_PTR[] = @cfunction(snoptc_usrfun_trampoline, Cvoid,
        (Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cint}, Ptr{UInt8},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cint}))

    SNOPT_SNLOG_CALLBACK_PTR[] = @cfunction(snopt_snlog_trampoline, Cvoid,
        (Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cint}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{UInt8}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cint}, Ptr{UInt8}, Ptr{Cint},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cdouble}, Ptr{Cint}))

    SNOPT_SNSTOP_CALLBACK_PTR[] = @cfunction(snopt_snstop_trampoline, Cvoid,
        (Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cint}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
         Ptr{UInt8}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
         Ptr{Cdouble}, Ptr{Cint}, Ptr{UInt8}, Ptr{Cint},
         Ptr{Cint}, Ptr{Cint}, Ptr{Cdouble}, Ptr{Cint}))
    return nothing
end

function snopt_callback_pointer(ptr::Base.RefValue{Ptr{Cvoid}})
    callback = ptr[]
    callback == C_NULL && error("SNOPT callback pointers were not initialized")
    return callback
end

"""
    make_snlog(callback)

Wrap `callback` in a function that SNOPT can call once per major iteration.

SNOPT.jl calls `callback` with a [`SnoptMajorLog`](@ref). The function replaces
SNOPT's routine `snLog`, which writes the major-iteration lines of the print and
summary files, so these files have no such lines. SNOPT ignores the return value of
`callback`; use [`make_snstop`](@ref) to stop the solve. An exception from `callback`
is thrown again after the solve ends. The solve functions call `make_snlog` when they
receive the `snlog` keyword, so a direct call is rarely necessary.
"""
function make_snlog(callback)
    state = SnoptCallbackState()

    function snlog(iAbort_::Ptr{Cint}, KTcond_::Ptr{Cint},
                   MjrPrt_::Ptr{Cint}, minimz_::Ptr{Cint},
                   n_::Ptr{Cint}, nb_::Ptr{Cint}, nnCon0_::Ptr{Cint},
                   nnObj_::Ptr{Cint}, nS_::Ptr{Cint},
                   itn_::Ptr{Cint}, nMajor_::Ptr{Cint},
                   nMinor_::Ptr{Cint}, nSwap_::Ptr{Cint},
                   condHz_::Ptr{Cdouble}, iObj_::Ptr{Cint},
                   sclObj_::Ptr{Cdouble}, ObjAdd_::Ptr{Cdouble},
                   fObj_::Ptr{Cdouble}, fMrt_::Ptr{Cdouble},
                   PenNrm_::Ptr{Cdouble}, step_::Ptr{Cdouble},
                   prInf_::Ptr{Cdouble}, duInf_::Ptr{Cdouble},
                   vimax_::Ptr{Cdouble}, virel_::Ptr{Cdouble},
                   hs_::Ptr{Cint}, ne_::Ptr{Cint},
                   nlocJ_::Ptr{Cint}, locJ_::Ptr{Cint},
                   indJ_::Ptr{Cint}, Jcol_::Ptr{Cdouble},
                   Ascale_::Ptr{Cdouble}, bl_::Ptr{Cdouble},
                   bu_::Ptr{Cdouble}, Fx_::Ptr{Cdouble},
                   fCon_::Ptr{Cdouble}, yCon_::Ptr{Cdouble},
                   x_::Ptr{Cdouble}, cu_::Ptr{UInt8},
                   lencu_::Ptr{Cint}, iu_::Ptr{Cint},
                   leniu_::Ptr{Cint}, ru_::Ptr{Cdouble},
                   lenru_::Ptr{Cint}, cw_::Ptr{UInt8},
                   lencw_::Ptr{Cint}, iw_::Ptr{Cint},
                   leniw_::Ptr{Cint}, rw_::Ptr{Cdouble},
                   lenrw_::Ptr{Cint})::Cvoid
        try
            n = Int(unsafe_load(n_))
            nb = Int(unsafe_load(nb_))
            nncon = Int(unsafe_load(nnCon0_))
            ktcond = unsafe_wrap(Array, KTcond_, 2)
            penalty = unsafe_wrap(Array, PenNrm_, 4)
            objective_add = unsafe_load(ObjAdd_)
            f_objective = unsafe_load(fObj_)
            f_merit = unsafe_load(fMrt_)
            objective_scale = unsafe_load(sclObj_)
            iobj = Int(unsafe_load(iObj_))
            x_values = copy_cdouble_vector(x_, nb)
            linear_objective = (iobj > 0 && n + iobj <= length(x_values)) ?
                x_values[n + iobj] : 0.0
            event = SnoptMajorLog(
                Int(unsafe_load(itn_)),
                Int(unsafe_load(nMajor_)),
                Int(unsafe_load(nMinor_)),
                Int(unsafe_load(nS_)),
                Int(unsafe_load(nSwap_)),
                objective_add + linear_objective + f_objective,
                objective_add + linear_objective + f_merit,
                Float64(penalty[3]),
                unsafe_load(step_),
                unsafe_load(prInf_),
                unsafe_load(duInf_),
                unsafe_load(vimax_),
                unsafe_load(virel_),
                unsafe_load(condHz_),
                objective_scale,
                objective_add,
                f_objective,
                f_merit,
                Int(unsafe_load(minimz_)),
                n,
                nb,
                nncon,
                Int(unsafe_load(nnObj_)),
                (ktcond[1] != 0, ktcond[2] != 0),
                x_values,
                copy_cdouble_vector(fCon_, nncon),
                copy_cdouble_vector(Fx_, nncon),
                copy_cdouble_vector(yCon_, nncon),
                copy_cint32_vector(hs_, nb)
            )
            unsafe_store!(iAbort_, call_progress(callback, event) ? Cint(0) : Cint(1))
        catch err
            record_callback_exception!(state, err)
            unsafe_store!(iAbort_, Cint(1))
        end
        return
    end
    return register_callback_state!(snlog, state)
end

"""
    make_snstop(callback)

Wrap `callback` in a function that SNOPT can call once per major iteration.

SNOPT.jl calls `callback` with a [`SnoptStopEvent`](@ref). If it returns `false`,
SNOPT stops with status code 74 (`SnoptStatus.StopInMonitor`). The solve functions call
`make_snstop` when they receive the `snstop` keyword, so a direct call is rarely
necessary.
"""
function make_snstop(callback)
    state = SnoptCallbackState()

    function snstop(iAbort_::Ptr{Cint}, KTcond_::Ptr{Cint},
                    MjrPrt_::Ptr{Cint}, minimz_::Ptr{Cint},
                    m_::Ptr{Cint}, maxS_::Ptr{Cint},
                    n_::Ptr{Cint}, nb_::Ptr{Cint},
                    nnCon0_::Ptr{Cint}, nnCon_::Ptr{Cint},
                    nnObj0_::Ptr{Cint}, nnObj_::Ptr{Cint}, nS_::Ptr{Cint},
                    itn_::Ptr{Cint}, nMajor_::Ptr{Cint},
                    nMinor_::Ptr{Cint}, nSwap_::Ptr{Cint},
                    condHz_::Ptr{Cdouble}, iObj_::Ptr{Cint},
                    sclObj_::Ptr{Cdouble}, ObjAdd_::Ptr{Cdouble},
                    fObj_::Ptr{Cdouble}, fMrt_::Ptr{Cdouble},
                    PenNrm_::Ptr{Cdouble}, step_::Ptr{Cdouble},
                    prInf_::Ptr{Cdouble}, duInf_::Ptr{Cdouble},
                    vimax_::Ptr{Cdouble}, virel_::Ptr{Cdouble},
                    hs_::Ptr{Cint}, ne_::Ptr{Cint},
                    nlocJ_::Ptr{Cint}, locJ_::Ptr{Cint},
                    indJ_::Ptr{Cint}, Jcol_::Ptr{Cdouble},
                    negCon_::Ptr{Cint},
                    Ascale_::Ptr{Cdouble}, bl_::Ptr{Cdouble},
                    bu_::Ptr{Cdouble}, Fx_::Ptr{Cdouble},
                    fCon_::Ptr{Cdouble},
                    gCon_::Ptr{Cdouble}, gObj_::Ptr{Cdouble},
                    yCon_::Ptr{Cdouble}, pi_::Ptr{Cdouble},
                    rc_::Ptr{Cdouble}, rg_::Ptr{Cdouble},
                    x_::Ptr{Cdouble}, cu_::Ptr{UInt8},
                    lencu_::Ptr{Cint}, iu_::Ptr{Cint},
                    leniu_::Ptr{Cint}, ru_::Ptr{Cdouble},
                    lenru_::Ptr{Cint}, cw_::Ptr{UInt8},
                    lencw_::Ptr{Cint}, iw_::Ptr{Cint},
                    leniw_::Ptr{Cint}, rw_::Ptr{Cdouble},
                    lenrw_::Ptr{Cint})::Cvoid
        try
            m = Int(unsafe_load(m_))
            maxs = Int(unsafe_load(maxS_))
            n = Int(unsafe_load(n_))
            nb = Int(unsafe_load(nb_))
            nncon0 = Int(unsafe_load(nnCon0_))
            nncon = Int(unsafe_load(nnCon_))
            nnobj0 = Int(unsafe_load(nnObj0_))
            nnobj = Int(unsafe_load(nnObj_))
            negcon = Int(unsafe_load(negCon_))
            ktcond = unsafe_wrap(Array, KTcond_, 2)
            penalty = unsafe_wrap(Array, PenNrm_, 4)
            objective_add = unsafe_load(ObjAdd_)
            f_objective = unsafe_load(fObj_)
            f_merit = unsafe_load(fMrt_)
            objective_scale = unsafe_load(sclObj_)
            iobj = Int(unsafe_load(iObj_))
            x_values = copy_cdouble_vector(x_, nb)
            linear_objective = (iobj > 0 && n + iobj <= length(x_values)) ?
                x_values[n + iobj] : 0.0
            event = SnoptStopEvent(
                Int(unsafe_load(itn_)),
                Int(unsafe_load(nMajor_)),
                Int(unsafe_load(nMinor_)),
                Int(unsafe_load(nS_)),
                maxs,
                Int(unsafe_load(nSwap_)),
                objective_add + linear_objective + f_objective,
                objective_add + linear_objective + f_merit,
                Float64(penalty[3]),
                unsafe_load(step_),
                unsafe_load(prInf_),
                unsafe_load(duInf_),
                unsafe_load(vimax_),
                unsafe_load(virel_),
                unsafe_load(condHz_),
                objective_scale,
                objective_add,
                f_objective,
                f_merit,
                Int(unsafe_load(minimz_)),
                m,
                n,
                nb,
                nncon,
                nnobj,
                negcon,
                (ktcond[1] != 0, ktcond[2] != 0),
                x_values,
                copy_cdouble_vector(bl_, nb),
                copy_cdouble_vector(bu_, nb),
                copy_cdouble_vector(fCon_, nncon0),
                copy_cdouble_vector(Fx_, nncon0),
                copy_cdouble_vector(gCon_, negcon),
                copy_cdouble_vector(gObj_, nnobj0),
                copy_cdouble_vector(yCon_, nncon0),
                copy_cdouble_vector(pi_, m),
                copy_cdouble_vector(rc_, nb),
                copy_cdouble_vector(rg_, maxs),
                copy_cint32_vector(hs_, nb)
            )
            unsafe_store!(iAbort_, call_progress(callback, event) ? Cint(0) : Cint(1))
        catch err
            record_callback_exception!(state, err)
            unsafe_store!(iAbort_, Cint(1))
        end
        return
    end
    return register_callback_state!(snstop, state)
end

"""
    make_objfun(eval_obj, eval_grad, workspace; callback = nothing)
    make_objfun(eval_obj, eval_grad, ws_iw; callback = nothing)

Wrap `eval_obj(x)` and `eval_grad(g, x)` in the objective function of a
[`SnoptB`](@ref) problem.

`eval_obj(x)` returns the objective value; `eval_grad(g, x)` writes every entry of the
gradient into `g`. `workspace` is the [`SNOPT.SnoptWorkspace`](@ref) of the problem;
`ws_iw` is its integer work array `workspace.iw`.

If `callback` is a function, it is called after each objective evaluation with a
`NamedTuple` with the fields `kind = :objective`, `mode`, `major_iter`, `minor_iter`,
`x` and `f`. If it returns `false`, SNOPT stops. During a solve, `major_iter` and
`minor_iter` are `0`; use `snlog` for iteration counts.
"""
function make_objfun(eval_obj, eval_grad,
                     ws_iw::Vector{Int32}; callback=nothing)
    state = SnoptCallbackState()

    function objfun(mode_::Ptr{Cint}, nnobj_::Ptr{Cint}, x_::Ptr{Cdouble},
                    f_::Ptr{Cdouble}, g_::Ptr{Cdouble}, _::Ptr{Cint},
                    _::Ptr{UInt8}, _::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cint},
                    _::Ptr{Cdouble}, _::Ptr{Cint})::Cvoid
        try
            mode  = unsafe_load(mode_)
            nnobj = Int(unsafe_load(nnobj_))
            x     = unsafe_wrap(Array, x_, nnobj)
            if mode == 0 || mode == 2
                f = eval_obj(x)
                unsafe_store!(f_, f)
                if callback !== nothing
                    major_itns, minor_itns = progress_iters(ws_iw)
                    event = (kind = :objective, mode = Int(mode),
                             major_iter = major_itns, minor_iter = minor_itns,
                             x = copy(x), f = f)
                    if !call_progress(callback, event)
                        unsafe_store!(mode_, Cint(-2))
                        return
                    end
                end
            end
            if mode == 1 || mode == 2
                g = unsafe_wrap(Array, g_, nnobj)
                eval_grad(g, x)
            end
        catch err
            record_callback_exception!(state, err)
            unsafe_store!(mode_, Cint(-2))
        end
        return
    end
    return register_callback_state!(objfun, state)
end

function make_objfun(eval_obj, eval_grad, log_fn::Function,
                     ws_iw::Vector{Int32})
    return make_objfun(eval_obj, eval_grad, ws_iw;
                       callback=legacy_progress_callback(log_fn))
end

make_objfun(eval_obj, eval_grad, workspace::SnoptWorkspace; callback=nothing) =
    make_objfun(eval_obj, eval_grad, workspace.iw; callback)

"""
    make_objfun(eval_fg, workspace; callback = nothing)

Wrap one function for the objective value and its gradient in the objective function
of a [`SnoptB`](@ref) problem, so that the two share their computations.

`eval_fg(g, x)` returns the objective value. If `g` is an array, it also writes every
entry of the gradient into `g`. `g` is `nothing` when SNOPT requests the value only.
When SNOPT requests the gradient only, the return value is ignored.

`callback` works as in the form with two functions, and is called after `eval_fg`
returns.

# Examples

```julia
function eval_fg(g, x)
    r = x[1] - 2.0
    g === nothing || (g[1] = 2.0 * r)
    return r^2
end
objfun = make_objfun(eval_fg, workspace)
```
"""
function make_objfun(eval_fg, workspace::SnoptWorkspace; callback=nothing)
    state = SnoptCallbackState()
    ws_iw = workspace.iw

    function objfun(mode_::Ptr{Cint}, nnobj_::Ptr{Cint}, x_::Ptr{Cdouble},
                    f_::Ptr{Cdouble}, g_::Ptr{Cdouble}, _::Ptr{Cint},
                    _::Ptr{UInt8}, _::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cint},
                    _::Ptr{Cdouble}, _::Ptr{Cint})::Cvoid
        try
            mode  = unsafe_load(mode_)
            0 <= mode <= 2 || return
            nnobj = Int(unsafe_load(nnobj_))
            x     = unsafe_wrap(Array, x_, nnobj)
            g     = mode == 0 ? nothing : unsafe_wrap(Array, g_, nnobj)
            f     = eval_fg(g, x)
            # Mode 1 requests the gradient only; SNOPT keeps its own objective value.
            mode == 1 && return
            unsafe_store!(f_, f)
            if callback !== nothing
                major_itns, minor_itns = progress_iters(ws_iw)
                event = (kind = :objective, mode = Int(mode),
                         major_iter = major_itns, minor_iter = minor_itns,
                         x = copy(x), f = f)
                call_progress(callback, event) || unsafe_store!(mode_, Cint(-2))
            end
        catch err
            record_callback_exception!(state, err)
            unsafe_store!(mode_, Cint(-2))
        end
        return
    end
    return register_callback_state!(objfun, state)
end

"""
    make_confun(eval_con, eval_jac, J, workspace; callback = nothing)
    make_confun(eval_con, eval_jac, J, ws_iw; callback = nothing)
    make_confun(eval_con, eval_jac, J)

Wrap `eval_con(c, x)` and `eval_jac(vals, x)` in the constraint function of a
[`SnoptB`](@ref) problem.

`eval_con(c, x)` writes every constraint value into `c`. `eval_jac(vals, x)` writes
the Jacobian entries into `vals`, in the order of `J.nzval`. `workspace` is the
[`SNOPT.SnoptWorkspace`](@ref) of the problem; `ws_iw` is its integer work array
`workspace.iw`.

If `callback` is a function, it is called after each constraint evaluation with a
`NamedTuple` with the fields `kind = :constraint`, `mode`, `major_iter`,
`minor_iter`, `x` and `c`. If it returns `false`, SNOPT stops. During a solve,
`major_iter` and `minor_iter` are `0`; use `snlog` for iteration counts.
"""
function make_confun(eval_con, eval_jac, J,
                     ws_iw::Vector{Int32}; callback=nothing)
    state = SnoptCallbackState()

    function confun(mode_::Ptr{Cint}, nncon_::Ptr{Cint}, nnjac_::Ptr{Cint},
                    _::Ptr{Cint}, x_::Ptr{Cdouble}, c_::Ptr{Cdouble},
                    J_::Ptr{Cdouble}, _::Ptr{Cint},
                    _::Ptr{UInt8}, _::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cint},
                    _::Ptr{Cdouble}, _::Ptr{Cint})::Cvoid
        try
            mode  = unsafe_load(mode_)
            nncon = Int(unsafe_load(nncon_))
            nnjac = Int(unsafe_load(nnjac_))
            x     = unsafe_wrap(Array, x_, nnjac)
            if mode == 0 || mode == 2
                c = unsafe_wrap(Array, c_, nncon)
                eval_con(c, x)
                if callback !== nothing
                    major_itns, minor_itns = progress_iters(ws_iw)
                    event = (kind = :constraint, mode = Int(mode),
                             major_iter = major_itns, minor_iter = minor_itns,
                             x = copy(x), c = copy(c))
                    if !call_progress(callback, event)
                        unsafe_store!(mode_, Cint(-2))
                        return
                    end
                end
            end
            if mode == 1 || mode == 2
                jnzval = unsafe_wrap(Array, J_, nnz(J))
                eval_jac(jnzval, x)
            end
        catch err
            record_callback_exception!(state, err)
            unsafe_store!(mode_, Cint(-2))
        end
        return
    end
    return register_callback_state!(confun, state)
end

make_confun(eval_con, eval_jac, J) =
    make_confun(eval_con, eval_jac, J, Int32[])

make_confun(eval_cj, J::SparseMatrixCSC, ws_iw::Vector{Int32}; callback=nothing) =
    throw(ArgumentError("make_confun(eval_cj, J, workspace) takes the workspace, not its field `iw`"))

make_confun(eval_con, eval_jac, J, workspace::SnoptWorkspace; callback=nothing) =
    make_confun(eval_con, eval_jac, J, workspace.iw; callback)

"""
    make_confun(eval_cj, J, workspace; callback = nothing)

Wrap one function for the constraint values and their Jacobian in the constraint
function of a [`SnoptB`](@ref) problem, so that the two share their computations.

`eval_cj(c, vals, x)` writes every constraint value into `c` and the Jacobian entries
into `vals`, in the order of `J.nzval`. `c` is `nothing` when SNOPT requests the
Jacobian only, and `vals` is `nothing` when SNOPT requests the values only. The return
value is ignored.

`callback` works as in the form with two functions. It is called after `eval_cj`
returns, when `c` is an array.

# Examples

```julia
function eval_cj(c, vals, x)
    c === nothing || (c[1] = x[1] * x[2])
    vals === nothing || (vals[1] = x[2]; vals[2] = x[1])
    return
end
confun = make_confun(eval_cj, J, workspace)
```
"""
function make_confun(eval_cj, J, workspace::SnoptWorkspace; callback=nothing)
    state = SnoptCallbackState()
    ws_iw = workspace.iw

    function confun(mode_::Ptr{Cint}, nncon_::Ptr{Cint}, nnjac_::Ptr{Cint},
                    _::Ptr{Cint}, x_::Ptr{Cdouble}, c_::Ptr{Cdouble},
                    J_::Ptr{Cdouble}, _::Ptr{Cint},
                    _::Ptr{UInt8}, _::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cint},
                    _::Ptr{Cdouble}, _::Ptr{Cint})::Cvoid
        try
            mode  = unsafe_load(mode_)
            0 <= mode <= 2 || return
            nncon = Int(unsafe_load(nncon_))
            nnjac = Int(unsafe_load(nnjac_))
            x     = unsafe_wrap(Array, x_, nnjac)
            c     = mode == 1 ? nothing : unsafe_wrap(Array, c_, nncon)
            vals  = mode == 0 ? nothing : unsafe_wrap(Array, J_, nnz(J))
            eval_cj(c, vals, x)
            if callback !== nothing && c !== nothing
                major_itns, minor_itns = progress_iters(ws_iw)
                event = (kind = :constraint, mode = Int(mode),
                         major_iter = major_itns, minor_iter = minor_itns,
                         x = copy(x), c = copy(c))
                call_progress(callback, event) || unsafe_store!(mode_, Cint(-2))
            end
        catch err
            record_callback_exception!(state, err)
            unsafe_store!(mode_, Cint(-2))
        end
        return
    end
    return register_callback_state!(confun, state)
end

"""
    make_usrfun_a(eval_F; eval_G = nothing, callback = nothing)

Wrap `eval_F(F, x)` and `eval_G(G, x)` in the user function of a [`SnoptA`](@ref)
problem.

`eval_F(F, x)` writes every row value into `F`. `eval_G(G, x)` writes the derivative
at position `(iGfun[k], jGvar[k])` into `G[k]`. If `eval_G` is `nothing`, SNOPT
estimates the derivatives by finite differences; then set the option
`"Derivative option"` to `0`.

If `callback` is a function, it is called after each evaluation of `F` with a
`NamedTuple` with the fields `kind = :function`, `x` and `F`. If it returns `false`,
SNOPT stops.
"""
function make_usrfun_a(eval_F; eval_G=nothing, callback=nothing)
    state = SnoptCallbackState()

    function usrfun(status_::Ptr{Cint}, n_::Ptr{Cint}, x_::Ptr{Cdouble},
                    needF_::Ptr{Cint}, neF_::Ptr{Cint}, F_::Ptr{Cdouble},
                    needG_::Ptr{Cint}, neG_::Ptr{Cint}, G_::Ptr{Cdouble},
                    _::Ptr{UInt8}, _::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cint},
                    _::Ptr{Cdouble}, _::Ptr{Cint})::Cvoid
        try
            n     = Int(unsafe_load(n_))
            needF = Int(unsafe_load(needF_))
            neF   = Int(unsafe_load(neF_))
            needG = Int(unsafe_load(needG_))
            neG   = Int(unsafe_load(neG_))
            x     = unsafe_wrap(Array, x_, n)
            if needF > 0
                F = unsafe_wrap(Array, F_, neF)
                eval_F(F, x)
                if callback !== nothing
                    event = (kind = :function, x = copy(x), F = copy(F))
                    if !call_progress(callback, event)
                        unsafe_store!(status_, Cint(-2))
                        return
                    end
                end
            end
            if needG > 0 && eval_G !== nothing
                G = unsafe_wrap(Array, G_, neG)
                eval_G(G, x)
            end
        catch err
            record_callback_exception!(state, err)
            unsafe_store!(status_, Cint(-2))
        end
        return
    end
    return register_callback_state!(usrfun, state)
end

"""
    make_usrfun_c(eval_obj, eval_grad, eval_con, eval_jac, J, workspace; callback = nothing)
    make_usrfun_c(eval_obj, eval_grad, eval_con, eval_jac, J, ws_iw; callback = nothing)
    make_usrfun_c(eval_obj, eval_grad, eval_con, eval_jac, J)

Wrap the objective and constraint functions in the user function of a
[`SnoptC`](@ref) problem.

The four functions have the same form as in [`snopt`](@ref): `eval_obj(x)` returns the
objective, `eval_grad(g, x)` writes the gradient, `eval_con(c, x)` writes the
constraint values, and `eval_jac(vals, x)` writes the Jacobian entries in the order of
`J.nzval`. `workspace` is the [`SNOPT.SnoptWorkspace`](@ref) of the problem; `ws_iw`
is its integer work array `workspace.iw`.

If `callback` is a function, it is called after each evaluation with a `NamedTuple`
with the fields `kind = :combined`, `mode`, `major_iter`, `minor_iter`, `x`, `f` and
`c`. If it returns `false`, SNOPT stops. During a solve, `major_iter` and `minor_iter`
are `0`; use `snlog` for iteration counts.
"""
function make_usrfun_c(eval_obj, eval_grad,
                       eval_con, eval_jac, J,
                       ws_iw::Vector{Int32}; callback=nothing)
    state = SnoptCallbackState()

    function usrfun(mode_::Ptr{Cint}, nnobj_::Ptr{Cint}, nncon_::Ptr{Cint},
                    nnjac_::Ptr{Cint}, nnL_::Ptr{Cint}, negcon_::Ptr{Cint},
                    x_::Ptr{Cdouble}, fobj_::Ptr{Cdouble}, gobj_::Ptr{Cdouble},
                    fcon_::Ptr{Cdouble}, gcon_::Ptr{Cdouble}, _::Ptr{Cint},
                    _::Ptr{UInt8}, _::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cint},
                    _::Ptr{Cdouble}, _::Ptr{Cint})::Cvoid
        try
            mode   = Int(unsafe_load(mode_))
            nnobj  = Int(unsafe_load(nnobj_))
            nncon  = Int(unsafe_load(nncon_))
            nnjac  = Int(unsafe_load(nnjac_))
            nnL    = Int(unsafe_load(nnL_))
            negcon = Int(unsafe_load(negcon_))
            x      = unsafe_wrap(Array, x_, nnL)
            if mode == 0 || mode == 2
                f = eval_obj(x)
                unsafe_store!(fobj_, f)
                c = unsafe_wrap(Array, fcon_, nncon)
                eval_con(c, x)
                if callback !== nothing
                    major_itns, minor_itns = progress_iters(ws_iw)
                    event = (kind = :combined, mode = mode,
                             major_iter = major_itns, minor_iter = minor_itns,
                             x = copy(x), f = f, c = copy(c))
                    if !call_progress(callback, event)
                        unsafe_store!(mode_, Cint(-2))
                        return
                    end
                end
            end
            if mode == 1 || mode == 2
                g = unsafe_wrap(Array, gobj_, nnobj)
                eval_grad(g, x)
                negcon == nnz(J) || throw(DimensionMismatch(
                    "SNOPT-C passed negcon=$negcon but J has $(nnz(J)) nonzeros; " *
                    "Jacobian sparsity pattern is inconsistent"))
                jnzval = unsafe_wrap(Array, gcon_, negcon)
                eval_jac(jnzval, x)
            end
        catch err
            record_callback_exception!(state, err)
            unsafe_store!(mode_, Cint(-2))
        end
        return
    end
    return register_callback_state!(usrfun, state)
end

function make_usrfun_c(eval_obj, eval_grad,
                       eval_con, eval_jac, J)
    return make_usrfun_c(eval_obj, eval_grad, eval_con, eval_jac, J, Int32[])
end

make_usrfun_c(eval_obj, eval_grad, eval_con, eval_jac, J,
              workspace::SnoptWorkspace; callback=nothing) =
    make_usrfun_c(eval_obj, eval_grad, eval_con, eval_jac, J, workspace.iw; callback)

"""
    make_usrfun_c(eval_all, J, workspace; callback = nothing)

Wrap one function for the objective, the constraints and their derivatives in the user
function of a [`SnoptC`](@ref) problem. SNOPT then calls user code one time for each
point, so that a model which gives the objective and the constraints together, such as
a trajectory propagation, runs one time.

`eval_all(g, c, vals, x)` returns the objective value. It writes the gradient into
`g`, the constraint values into `c`, and the Jacobian entries into `vals` in the order
of `J.nzval`. An argument that SNOPT does not request is `nothing`:

| SNOPT requests | `g` | `c` | `vals` | Return value |
| --- | --- | --- | --- | --- |
| values | `nothing` | array | `nothing` | objective |
| derivatives | array | `nothing` | array | ignored |
| values and derivatives | array | array | array | objective |

`callback` works as in the form with four functions. It is called after `eval_all`
returns, when `c` is an array.

# Examples

```julia
function eval_all(g, c, vals, x)
    g === nothing || (g[1] = 2.0 * (x[1] - 2.0))
    c === nothing || (c[1] = x[1])
    vals === nothing || (vals[1] = 1.0)
    return (x[1] - 2.0)^2
end
usrfun = make_usrfun_c(eval_all, J, workspace)
```
"""
function make_usrfun_c(eval_all, J, workspace::SnoptWorkspace; callback=nothing)
    state = SnoptCallbackState()
    ws_iw = workspace.iw

    function usrfun(mode_::Ptr{Cint}, nnobj_::Ptr{Cint}, nncon_::Ptr{Cint},
                    _::Ptr{Cint}, nnL_::Ptr{Cint}, negcon_::Ptr{Cint},
                    x_::Ptr{Cdouble}, fobj_::Ptr{Cdouble}, gobj_::Ptr{Cdouble},
                    fcon_::Ptr{Cdouble}, gcon_::Ptr{Cdouble}, _::Ptr{Cint},
                    _::Ptr{UInt8}, _::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cint},
                    _::Ptr{Cdouble}, _::Ptr{Cint})::Cvoid
        try
            mode   = Int(unsafe_load(mode_))
            0 <= mode <= 2 || return
            nnobj  = Int(unsafe_load(nnobj_))
            nncon  = Int(unsafe_load(nncon_))
            nnL    = Int(unsafe_load(nnL_))
            negcon = Int(unsafe_load(negcon_))
            x      = unsafe_wrap(Array, x_, nnL)
            if mode == 0
                g = vals = nothing
            else
                negcon == nnz(J) || throw(DimensionMismatch(
                    "SNOPT-C passed negcon=$negcon but J has $(nnz(J)) nonzeros; " *
                    "Jacobian sparsity pattern is inconsistent"))
                g    = unsafe_wrap(Array, gobj_, nnobj)
                vals = unsafe_wrap(Array, gcon_, negcon)
            end
            c = mode == 1 ? nothing : unsafe_wrap(Array, fcon_, nncon)
            f = eval_all(g, c, vals, x)
            # Mode 1 requests the derivatives only; SNOPT keeps its own objective value.
            mode == 1 && return
            unsafe_store!(fobj_, f)
            if callback !== nothing
                major_itns, minor_itns = progress_iters(ws_iw)
                event = (kind = :combined, mode = mode,
                         major_iter = major_itns, minor_iter = minor_itns,
                         x = copy(x), f = f, c = copy(c))
                call_progress(callback, event) || unsafe_store!(mode_, Cint(-2))
            end
        catch err
            record_callback_exception!(state, err)
            unsafe_store!(mode_, Cint(-2))
        end
        return
    end
    return register_callback_state!(usrfun, state)
end

"""
    make_dummy_confun()

Return a constraint function that does nothing, for a [`SnoptB`](@ref) problem without
constraints.

SNOPT needs a constraint function even when there are no nonlinear constraints.
"""
function make_dummy_confun()
    function dummy_confun(_::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cint},
                          _::Ptr{Cdouble}, _::Ptr{Cdouble}, _::Ptr{Cdouble},
                          _::Ptr{Cint}, _::Ptr{UInt8}, _::Ptr{Cint},
                          _::Ptr{Cint}, _::Ptr{Cint}, _::Ptr{Cdouble}, _::Ptr{Cint})::Cvoid
        return
    end
    return dummy_confun
end
