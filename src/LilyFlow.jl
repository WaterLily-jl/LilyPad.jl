import WaterLily: @loop, inside_u, ∂, μddn, perBC!

"""
    LilyFlow{D,T,...} <: WaterLily.AbstractFlow{D,T}
    LilyFlow(dims, uBC; Δt=0.25, kwargs...)

Thin wrapper around `WaterLily.Flow` that overrides `mom_predict!`, `mom_correct!`
`BDIM!` and `CFL` with semi-Lagrangian advection functions, stable for `νΔt ≤ 1/3`.
`g` and `udf` throw.

The time step `Δt` is fixed: it is stored when the flow is built, where `νΔt ≤ 1/3` is checked,
and `CFL` returns it after every step. `WaterLily.Simulation` does not pass its `Δt` to `flow_ctor`,
so give the same `Δt` to both, as `LilyPadSim` does.
"""
struct LilyFlow{D, T, Sf<:AbstractArray{T}, Vf<:AbstractArray{T}, Tf<:AbstractArray{T}, Lf} <: AbstractFlow{D,T}
    flow :: Flow{D,T,Sf,Vf,Tf,Lf}
    Δt :: T # fixed time step, returned by `CFL`
end
function LilyFlow(args...; Δt=0.25, kwargs...)
    flow = Flow(args...; kwargs...)
    isnothing(flow.g) || throw(ArgumentError("LilyFlow does not support `g`"))
    flow.ν * Δt ≤ 1/3 || throw(ArgumentError("LilyFlow needs νΔt ≤ 1/3, got $(flow.ν * Δt)"))
    LilyFlow(flow, eltype(flow.p)(Δt))
end

Base.getproperty(a::LilyFlow, name::Symbol) =
    name ∈ (:flow, :Δt) ? getfield(a, name) : getproperty(getfield(a, :flow), name)

"""    mom_predict!(a::LilyFlow, t₀, Δt)

Semi-Lagrangian predictor: self-advect `u⁰` and apply BDIM blending.
"""
function WaterLily.mom_predict!(a::LilyFlow{D}, t₀, Δt; udf=nothing, kwargs...) where D
    isnothing(udf) || throw(ArgumentError("LilyFlow does not support `udf`"))
    advect!(a.f, a.u⁰, a.u⁰, Δt, a.V, a.perdir, a.ν)
    BDIM!(a)
end

"""    mom_correct!(a::LilyFlow, t, Δt)

Semi-Lagrangian corrector: advect `u⁰ - 0.5*dt*μ₀*∇p` under the averaged
velocity `0.5*(u⁰+u_pred)` and apply BDIM blending. Overwrites `u⁰` with the advected source.
"""
function WaterLily.mom_correct!(a::LilyFlow{D}, t, Δt; kwargs...) where D
    dt = Δt
    a.u .= (a.u .+ a.u⁰) ./ 2
    @loop a.u⁰[Ii] -= (dt / 2) * a.μ₀[Ii] * ∂(last(Tuple(Ii)), front(Ii), a.p) over Ii ∈ inside_u(size(a.p))
    perBC!(a.u⁰, a.perdir)
    advect!(a.f, a.u⁰, a.u, dt, a.V, a.perdir, a.ν)
    BDIM!(a)
end

"""
    CFL(a::LilyFlow)

Return the fixed time step `a.Δt`: semi-Lagrangian advection has no CFL limit to adapt the step to.
`sim_step!` makes the returned value the next step, so a `sim.clock` set to another `Δt` lasts one step.
"""
WaterLily.CFL(a::LilyFlow; kwargs...) = a.Δt

"""
    BDIM!(a::LilyFlow)

Semi-Lagrangian BDIM blending on the advected velocity field (`advect!` has already subtracted `V`).
"""
BDIM!(a::LilyFlow) = @loop a.u[Ii] = μddn(Ii, a.μ₁, a.f) + a.V[Ii] + a.μ₀[Ii] * a.f[Ii] over Ii ∈ inside_u(size(a.p))

