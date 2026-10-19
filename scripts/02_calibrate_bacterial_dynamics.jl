"""
Script 02: Coupled PK–PD–Bacterial Dynamics — HRZE
Gate 2 (EBA consistency) + Gate 3 (HRZE culture conversion / relapse)

Couples:
  1. Pre-computed steady-state plasma PK (script 01 output)
  2. Lesion-site free drug concentrations (fu × Kp)
  3. Emax drug kill per subpopulation
  4. Dynamic burden-dependent immune killing
  5. 4-state bacterial ODE (B_r, B_nr, B_i, B_p)

Treatment protocol (HRZE):
  Day  0– 56 : intensive (H + R + Z + E daily)
  Day 56–182 : continuation (H + R daily)
  Day 182–365: off treatment (immune surveillance only)

Calibration targets (HRZE control arm ONLY):
  EBA₀₋₂:    0.3–0.5 log₁₀ CFU/day   (Donald 1997; Jindani 1980)
  EBA₂₋₁₄:   0.10–0.25 log₁₀/day     (Mitchison; Sirgel 2005)
  Week-8 sputum culture conversion:  ~77%  (Dorman NEJM 2021)
  12-month unfavorable outcome:      ~15%  (Dorman NEJM 2021)
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "immune_interaction.jl"))
include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))

using .DrugKillRates, .ImmuneInteraction, .LesionPK
using DifferentialEquations, CSV, DataFrames, Plots, Printf

println("=" ^ 60)
println("Script 02: Bacterial dynamics — HRZE calibration")
println("=" ^ 60)

const ROOT = joinpath(@__DIR__, "..")

# ============================================================================
# 1. Load parameters
# ============================================================================
kill_params  = load_kill_params(joinpath(ROOT, "data", "parameters", "kill_rate_params.csv"))
lesion_params = load_lesion_params(joinpath(ROOT, "data", "parameters", "lesion_penetration.csv"))
immune_p     = default_immune_params()

# ============================================================================
# 2. Steady-state PK interpolation from script 01
# ============================================================================
pk_df = CSV.read(joinpath(ROOT, "results", "simulations", "pk_profiles.csv"), DataFrame)

const TAU_H     = 24.0   # dosing interval (hours)
const N_DOSES_PK = 14    # number of doses in script 01

function build_ss_interp(df, profile_id)
    d = df[df.profile_id .== profile_id, :]
    ss_start = (N_DOSES_PK - 1) * TAU_H
    ss = d[d.time_h .>= ss_start, :]
    t_local = collect(ss.time_h .- ss_start)
    C       = collect(ss.C_total_mg_L)
    n       = length(t_local)
    function interp(t_h::Float64)
        t_mod = mod(t_h, TAU_H)
        idx   = searchsortedfirst(t_local, t_mod)
        idx <= 1 && return C[1]
        idx > n  && return C[n]
        i = idx - 1
        frac = (t_mod - t_local[i]) / (t_local[i+1] - t_local[i])
        return C[i] + frac * (C[i+1] - C[i])
    end
end

const C_INH = build_ss_interp(pk_df, "isoniazid_slow")
const C_RIF = build_ss_interp(pk_df, "rifampicin")
const C_PZA = build_ss_interp(pk_df, "pyrazinamide")
const C_ETB = build_ss_interp(pk_df, "ethambutol")
const C_RPT = build_ss_interp(pk_df, "rifapentine")
const C_MOX = build_ss_interp(pk_df, "moxifloxacin")

println("PK interpolators built from script 01 profiles.")

# ============================================================================
# 3. HRZE treatment protocol
# ============================================================================
const INTENSIVE_DAYS    = 56.0   # 8 weeks
const CONTINUATION_DAYS = 182.0  # 26 weeks total

function hrze_concs(t_days::Float64)
    concs = Dict{Symbol, Float64}()
    t_days >= CONTINUATION_DAYS && return concs

    t_h = t_days * 24.0
    concs[:isoniazid]  = C_INH(t_h)
    concs[:rifampicin] = C_RIF(t_h)

    if t_days < INTENSIVE_DAYS
        concs[:pyrazinamide] = C_PZA(t_h)
        concs[:ethambutol]   = C_ETB(t_h)
    end
    return concs
end

# ============================================================================
# 4. Bacterial dynamics parameters  (all rates 1/day)
# ============================================================================
struct BactParams
    g_r::Float64       # intrinsic replicating growth rate
    K::Float64         # carrying capacity (CFU)
    mu_rn::Float64     # replicating → non-replicating
    mu_nr::Float64     # non-replicating → replicating
    phi_i::Float64     # macrophage uptake
    phi_e::Float64     # macrophage release
    sigma_rp::Float64  # replicating → persister
    sigma_pr::Float64  # persister → replicating
    sigma_np::Float64  # non-replicating → persister
    sigma_pn::Float64  # persister → non-replicating
    f_imm_r::Float64   # immune accessibility: replicating (1.0)
    f_imm_nr::Float64  # immune accessibility: caseum (low)
    f_imm_i::Float64   # immune accessibility: intracellular
    f_imm_p::Float64   # immune accessibility: persister (very low)
end

function default_bact_params()
    BactParams(
        0.05,     # g_r: slow net in-vivo growth (~14-day doubling when near K)
        1e9,      # K
        0.01,     # mu_rn
        0.005,    # mu_nr
        0.02,     # phi_i
        0.005,    # phi_e
        0.001,    # sigma_rp
        0.0005,   # sigma_pr
        0.001,    # sigma_np
        0.0003,   # sigma_pn
        1.0,      # f_imm_r
        0.1,      # f_imm_nr (caseum is avascular)
        0.5,      # f_imm_i
        0.02      # f_imm_p (persisters immune-invisible)
    )
end

const SUBPOP_SITE = Dict(
    :replicating    => :cellular_granuloma,
    :nonreplicating => :caseum,
    :intracellular  => :macrophage,
    :persister      => :macrophage,
)

# ============================================================================
# 5. Drug kill helpers
# ============================================================================
function site_drug_kill(drug::Symbol, subpop::Symbol, C_plasma::Float64, kp, lp)
    key_k = (drug, subpop)
    haskey(kp, key_k) || return 0.0
    site  = SUBPOP_SITE[subpop]
    key_l = (drug, site)
    C_free = haskey(lp, key_l) ? C_plasma * lp[key_l].fu * lp[key_l].Kp : C_plasma
    return emax_kill(C_free, kp[key_k])
end

function total_site_kill(C_dict::Dict{Symbol,Float64}, subpop::Symbol, kp, lp)
    s = 0.0
    for (drug, C_p) in C_dict
        s += site_drug_kill(drug, subpop, C_p, kp, lp)
    end
    return s
end

# ============================================================================
# 6. Coupled ODE
# ============================================================================
function coupled_bact!(du, u, p, t)
    bp, drug_fn, kp, lp, ip = p

    B_r  = max(u[1], 0.0)
    B_nr = max(u[2], 0.0)
    B_i  = max(u[3], 0.0)
    B_p  = max(u[4], 0.0)
    B_total = B_r + B_nr + B_i + B_p

    C_plasma  = drug_fn(t)
    k_drug_r  = total_site_kill(C_plasma, :replicating,    kp, lp)
    k_drug_nr = total_site_kill(C_plasma, :nonreplicating, kp, lp)
    k_drug_i  = total_site_kill(C_plasma, :intracellular,  kp, lp)
    k_drug_p  = total_site_kill(C_plasma, :persister,      kp, lp)

    k_imm   = immune_kill_rate(B_total, ip)
    growth  = bp.g_r * B_r * (1.0 - B_total / bp.K)

    du[1] = growth -
            k_drug_r * B_r -  bp.f_imm_r * k_imm * B_r -
            bp.mu_rn * B_r  + bp.mu_nr * B_nr -
            bp.phi_i * B_r  + bp.phi_e * B_i -
            bp.sigma_rp * B_r + bp.sigma_pr * B_p

    du[2] = bp.mu_rn * B_r - bp.mu_nr * B_nr -
            k_drug_nr * B_nr - bp.f_imm_nr * k_imm * B_nr -
            bp.sigma_np * B_nr + bp.sigma_pn * B_p

    du[3] = bp.phi_i * B_r - bp.phi_e * B_i -
            k_drug_i * B_i - bp.f_imm_i * k_imm * B_i

    du[4] = bp.sigma_rp * B_r + bp.sigma_np * B_nr -
            bp.sigma_pr * B_p - bp.sigma_pn * B_p -
            k_drug_p * B_p    - bp.f_imm_p * k_imm * B_p

    nothing
end

# ============================================================================
# 7. Solve
# ============================================================================
B_r0  = 5.0e7
B_nr0 = 3.0e7
B_i0  = 1.5e7
B_p0  = 5.0e6
u0    = [B_r0, B_nr0, B_i0, B_p0]
tspan = (0.0, 365.0)

bp    = default_bact_params()
p_ode = (bp, hrze_concs, kill_params, lesion_params, immune_p)

println("\nInitial bacterial load:")
@printf("  B_r = %.1e  B_nr = %.1e  B_i = %.1e  B_p = %.1e  (total = %.1e)\n",
        B_r0, B_nr0, B_i0, B_p0, sum(u0))

println("Solving coupled PK-PD-bacterial dynamics (HRZE, 365 days)...")

prob = ODEProblem(coupled_bact!, u0, tspan, p_ode)
sol  = solve(prob, Tsit5();
             saveat = 0.5,
             abstol = 1.0,        # 1 CFU precision
             reltol = 1e-4,
             isoutofdomain = (u, p, t) -> any(x -> x < 0, u),
             maxiters = 2_000_000)

if sol.retcode == ReturnCode.Success
    println("✓ ODE solved ($(length(sol.t)) time points)")
else
    @warn "ODE solver returned: $(sol.retcode)"
end

# ============================================================================
# 8. Observables
# ============================================================================
sputum(t) = max(sol(t)[1], 1.0)          # B_r only → sputum CFU

eba_0_2  = (log10(sputum(0.0)) - log10(sputum(2.0)))  / 2.0
eba_2_14 = (log10(sputum(2.0)) - log10(sputum(14.0))) / 12.0

const B_DETECT = 100.0
conversion_day = NaN
for t in 0.5:0.5:CONTINUATION_DAYS
    if sputum(t) < B_DETECT
        global conversion_day = t
        break
    end
end
conversion_week = conversion_day / 7.0
converted_wk8   = !isnan(conversion_day) && conversion_day <= 56.0

B_total_end_tx = sum(sol(CONTINUATION_DAYS))
B_total_12mo   = sum(sol(365.0))
relapsed       = B_total_12mo > 1e4

# ============================================================================
# 9. Gate 2: EBA
# ============================================================================
println("\n" * "=" ^ 60)
println("Gate 2: EBA Consistency")
println("=" ^ 60)

println("\n  Sputum B_r trajectory (days 0–14):")
for d in 0:14
    @printf("    Day %2d:  B_r = %.2e  log₁₀ = %.2f\n",
            d, sputum(Float64(d)), log10(sputum(Float64(d))))
end

eba_targets = [
    ("EBA₀₋₂ (INH-driven)",   eba_0_2,  0.20, 0.60),
    ("EBA₂₋₁₄ (sterilizing)", eba_2_14, 0.10, 0.25),
]

println("\n  EBA results:")
all_eba_pass = true
for (name, val, lo, hi) in eba_targets
    pass = lo <= val <= hi
    global all_eba_pass &= pass
    @printf("    %-30s  %6.3f log₁₀/day  [%.2f–%.2f]  %s\n",
            name, val, lo, hi, pass ? "✅" : "❌")
end
println(all_eba_pass ? "\n  ✅ Gate 2 PASSED" :
                       "\n  ❌ Gate 2 FAILED — kill rate calibration needed")

# ============================================================================
# 10. Gate 3: HRZE outcomes
# ============================================================================
println("\n" * "=" ^ 60)
println("Gate 3: HRZE Culture Conversion & Relapse")
println("=" ^ 60)

@printf("  Sputum conversion:  day %.1f  (week %.1f)  [target: 6–10 weeks]\n",
        isnan(conversion_day) ? -1.0 : conversion_day, conversion_week)
@printf("  Converted by wk 8:  %s  [target: ~77%%]\n", converted_wk8 ? "YES" : "NO")
@printf("  B_total end of tx:  %.2e CFU\n", B_total_end_tx)
@printf("  B_total 12 months:  %.2e CFU\n", B_total_12mo)
@printf("  Relapse:            %s  [target: ~15%% unfavorable]\n",
        relapsed ? "YES (rebound > 10⁴)" : "NO (contained)")

gate3_conv_pass = 6.0 <= conversion_week <= 10.0
println(gate3_conv_pass ? "\n  ✅ Conversion timing plausible" :
                          "\n  ❌ Conversion timing outside range")

# ============================================================================
# 11. Drug kill diagnostics
# ============================================================================
println("\n" * "=" ^ 60)
println("Kill rate diagnostics at peak drug concentration")
println("=" ^ 60)

t_peak   = 0.25   # approximately Tmax for most drugs (6 hours into day)
C_peak   = hrze_concs(t_peak)
subpops  = [:replicating, :nonreplicating, :intracellular, :persister]

println("\n  Plasma concs at t = $(t_peak) days:")
for (d, c) in sort(collect(C_peak), by=first)
    @printf("    %-15s  %.2f mg/L\n", d, c)
end

println("\n  Kill rates (1/day) at peak:")
@printf("    %-15s  %10s  %10s  %10s  %10s\n",
        "Drug", "replicat.", "non-repl.", "intracell.", "persister")
println("    " * "-" ^ 65)
for (drug, C_p) in sort(collect(C_peak), by=first)
    rates = [site_drug_kill(drug, sp, C_p, kill_params, lesion_params) for sp in subpops]
    @printf("    %-15s  %10.4f  %10.4f  %10.4f  %10.4f\n", drug, rates...)
end

totals = [total_site_kill(C_peak, sp, kill_params, lesion_params) for sp in subpops]
@printf("    %-15s  %10.4f  %10.4f  %10.4f  %10.4f\n", "TOTAL", totals...)

k_imm_0 = immune_kill_rate(sum(u0), immune_p)
@printf("\n  Immune kill rate at B_total=%.0e:  %.4f /day\n", sum(u0), k_imm_0)
@printf("  Net early decline rate for B_r:    %.4f /day  (= %.3f log₁₀/day)\n",
        totals[1] + k_imm_0 - bp.g_r * (1 - sum(u0)/bp.K),
        (totals[1] + k_imm_0 - bp.g_r * (1 - sum(u0)/bp.K)) / log(10))

# ============================================================================
# 12. Plots
# ============================================================================
println("\nGenerating diagnostic plots...")

t_plot  = sol.t
B_r_pl  = [max(sol.u[i][1], 1.0) for i in eachindex(sol.u)]
B_nr_pl = [max(sol.u[i][2], 1.0) for i in eachindex(sol.u)]
B_i_pl  = [max(sol.u[i][3], 1.0) for i in eachindex(sol.u)]
B_p_pl  = [max(sol.u[i][4], 1.0) for i in eachindex(sol.u)]
B_tot_pl = B_r_pl .+ B_nr_pl .+ B_i_pl .+ B_p_pl

p1 = plot(xlabel="Time (days)", ylabel="CFU", title="HRZE Bacterial Dynamics",
          yscale=:log10, legend=:topright, ylims=(1, 2e9))
plot!(p1, t_plot, B_r_pl,  lw=2, label="B_r (replicating)",    color=:red)
plot!(p1, t_plot, B_nr_pl, lw=2, label="B_nr (non-replicating)", color=:blue)
plot!(p1, t_plot, B_i_pl,  lw=2, label="B_i (intracellular)",   color=:green)
plot!(p1, t_plot, B_p_pl,  lw=2, label="B_p (persister)",       color=:purple)
plot!(p1, t_plot, B_tot_pl, lw=2, label="B_total", color=:black, ls=:dash)
vline!(p1, [INTENSIVE_DAYS],    ls=:dot, color=:gray,   label="End intensive")
vline!(p1, [CONTINUATION_DAYS], ls=:dot, color=:orange, label="End treatment")
hline!(p1, [B_DETECT], ls=:dash, color=:red, label="Detection limit", alpha=0.5)

# Early phase (EBA)
t_28   = filter(t -> t <= 28, t_plot)
idx_28 = 1:length(t_28)
p2 = plot(xlabel="Time (days)", ylabel="log₁₀ CFU", title="Early Bactericidal Activity")
plot!(p2, t_28, log10.(B_r_pl[idx_28]),  lw=2, color=:red, label="B_r")
plot!(p2, t_28, log10.(B_nr_pl[idx_28]), lw=2, color=:blue, label="B_nr")

# Post-treatment
t_post   = filter(t -> t >= 150, t_plot)
idx_post = findfirst(==(t_post[1]), t_plot):length(t_plot)
p3 = plot(xlabel="Time (days)", ylabel="log₁₀ CFU", title="Post-Treatment Surveillance")
plot!(p3, t_post, log10.(B_r_pl[idx_post]),  lw=2, color=:red,   label="B_r")
plot!(p3, t_post, log10.(B_nr_pl[idx_post]), lw=2, color=:blue,  label="B_nr")
plot!(p3, t_post, log10.(B_i_pl[idx_post]),  lw=2, color=:green, label="B_i")
plot!(p3, t_post, log10.(B_p_pl[idx_post]),  lw=2, color=:purple, label="B_p")
vline!(p3, [CONTINUATION_DAYS], ls=:dot, color=:orange, label="End treatment")

fig = plot(p1, p2, p3, layout=(1, 3), size=(1800, 500), margin=5Plots.mm)
savefig(fig, joinpath(ROOT, "results", "figures", "bacterial_dynamics_hrze.png"))

println("Saved: results/figures/bacterial_dynamics_hrze.png")

# ============================================================================
# 13. Summary and next steps
# ============================================================================
println("\n" * "=" ^ 60)
println("SUMMARY")
println("=" ^ 60)

println("""
  Gate 2 (EBA):      $(all_eba_pass ? "PASS ✅" : "FAIL ❌")
  Gate 3 (outcomes):  $(gate3_conv_pass ? "Conversion timing plausible ✅" : "Conversion timing off ❌")

  If EBA is too low:
    → kmax values in kill_rate_params.csv are underestimates
    → Extract from Gumbo 2023 (dkad029.pdf) HFS kill slopes
    → Or scale kmax_replicating by ~2–3× for INH/RIF/MOX

  If conversion too fast/slow:
    → Adjust mu_rn (repl→non-repl transition) and phi_i (uptake)
    → These control how quickly replicators feed into protected pools

  If relapse dynamics wrong:
    → Adjust sigma_pr (persister resuscitation), f_imm_nr (caseum shielding)
    → These drive post-treatment rebound
""")

# Save trajectory data
traj_df = DataFrame(
    time_days = sol.t,
    B_r       = [sol.u[i][1] for i in eachindex(sol.u)],
    B_nr      = [sol.u[i][2] for i in eachindex(sol.u)],
    B_i       = [sol.u[i][3] for i in eachindex(sol.u)],
    B_p       = [sol.u[i][4] for i in eachindex(sol.u)],
    B_total   = [sum(sol.u[i]) for i in eachindex(sol.u)],
)
CSV.write(joinpath(ROOT, "results", "simulations", "bacterial_trajectory_hrze.csv"), traj_df)
println("Saved: results/simulations/bacterial_trajectory_hrze.csv")

# ============================================================================
# 14. GATE 4: HPMZ PREDICTION — NO PARAMETER REFITTING
# ============================================================================
println("\n" * "=" ^ 60)
println("Gate 4: HPMZ Prediction (pure forward simulation)")
println("=" ^ 60)

const HPMZ_TREATMENT_DAYS = 119.0  # 17 weeks

function hpmz_concs(t_days::Float64)
    concs = Dict{Symbol, Float64}()
    t_days >= HPMZ_TREATMENT_DAYS && return concs
    t_h = t_days * 24.0
    concs[:isoniazid]   = C_INH(t_h)
    concs[:rifapentine]  = C_RPT(t_h)
    concs[:pyrazinamide] = C_PZA(t_h)
    concs[:moxifloxacin] = C_MOX(t_h)
    return concs
end

println("  HPMZ regimen: H+P+M+Z daily for 17 weeks ($(HPMZ_TREATMENT_DAYS) days)")
println("  Using SAME bacterial params, immune params, kill params — NO refitting")

p_ode_hpmz = (bp, hpmz_concs, kill_params, lesion_params, immune_p)

println("  Solving HPMZ bacterial dynamics (365 days)...")
prob_hpmz = ODEProblem(coupled_bact!, u0, tspan, p_ode_hpmz)
sol_hpmz  = solve(prob_hpmz, Tsit5();
                   saveat = 0.5,
                   abstol = 1.0,
                   reltol = 1e-4,
                   isoutofdomain = (u, p, t) -> any(x -> x < 0, u),
                   maxiters = 2_000_000)

if sol_hpmz.retcode == ReturnCode.Success
    println("  ODE solved ($(length(sol_hpmz.t)) time points)")
else
    @warn "HPMZ ODE solver returned: $(sol_hpmz.retcode)"
end

sputum_hpmz(t) = max(sol_hpmz(t)[1], 1.0)

eba_0_2_hpmz  = (log10(sputum_hpmz(0.0)) - log10(sputum_hpmz(2.0)))  / 2.0
eba_2_14_hpmz = (log10(sputum_hpmz(2.0)) - log10(sputum_hpmz(14.0))) / 12.0

conversion_day_hpmz = NaN
for t in 0.5:0.5:HPMZ_TREATMENT_DAYS
    if sputum_hpmz(t) < B_DETECT
        global conversion_day_hpmz = t
        break
    end
end
conversion_week_hpmz = conversion_day_hpmz / 7.0
converted_wk8_hpmz   = !isnan(conversion_day_hpmz) && conversion_day_hpmz <= 56.0

B_total_end_tx_hpmz = sum(sol_hpmz(HPMZ_TREATMENT_DAYS))
B_total_12mo_hpmz   = sum(sol_hpmz(365.0))
relapsed_hpmz       = B_total_12mo_hpmz > 1e4

println("\n  HPMZ Results:")
@printf("    EBA 0-2:            %.3f log10/day\n", eba_0_2_hpmz)
@printf("    EBA 2-14:           %.3f log10/day\n", eba_2_14_hpmz)
@printf("    Sputum conversion:  day %.1f (week %.1f)  [target: faster than HRZE]\n",
        isnan(conversion_day_hpmz) ? -1.0 : conversion_day_hpmz, conversion_week_hpmz)
@printf("    Converted by wk 8:  %s  [target: ~92%%]\n", converted_wk8_hpmz ? "YES" : "NO")
@printf("    B_total end of tx:  %.2e CFU  (at day %.0f)\n",
        B_total_end_tx_hpmz, HPMZ_TREATMENT_DAYS)
@printf("    B_total 12 months:  %.2e CFU\n", B_total_12mo_hpmz)
@printf("    Relapse:            %s  [target: ~15.5%% unfavorable]\n",
        relapsed_hpmz ? "YES (rebound > 10^4)" : "NO (contained)")

# Gate 4 validation
println("\n  Gate 4 Assessment:")
println("  Study 31 HPMZ targets: week-8 conversion 91.8%, unfavorable 15.5%")
if converted_wk8_hpmz && !relapsed_hpmz
    println("  GATE 4: Typical patient converts by week 8 and no relapse — PLAUSIBLE")
elseif converted_wk8_hpmz && relapsed_hpmz
    println("  GATE 4: Converts by week 8 but RELAPSES — immune finishing may be insufficient")
elseif !converted_wk8_hpmz
    @printf("  GATE 4: Conversion at week %.1f (>8) — kill rates may need adjustment\n",
            conversion_week_hpmz)
end

# Compare HPMZ vs HRZE subpopulation trajectories
println("\n  Head-to-head comparison at key timepoints:")
@printf("    %-25s  %12s  %12s\n", "", "HRZE", "HPMZ")
println("    " * "-" ^ 50)
for (label, t_check) in [("Month 2 (day 60)", 60.0),
                          ("Month 4 (day 119)", 119.0),
                          ("Month 6 (day 182)", 182.0),
                          ("Month 12 (day 365)", 365.0)]
    bt_hrze = sum(sol(min(t_check, 365.0)))
    bt_hpmz = sum(sol_hpmz(min(t_check, 365.0)))
    @printf("    %-25s  %12.2e  %12.2e\n", label, bt_hrze, bt_hpmz)
end

println("\n  Subpopulation comparison at month 4 (day 119 — HPMZ end of treatment):")
@printf("    %-15s  %12s  %12s  %s\n", "Subpop", "HRZE", "HPMZ", "HPMZ advantage?")
println("    " * "-" ^ 60)
for (i, name) in enumerate(["B_r", "B_nr", "B_i", "B_p"])
    v_hrze = max(sol(119.0)[i], 1.0)
    v_hpmz = max(sol_hpmz(119.0)[i], 1.0)
    adv = v_hpmz < v_hrze ? "YES ($(round(v_hrze/v_hpmz, digits=1))x lower)" : "no"
    @printf("    %-15s  %12.2e  %12.2e  %s\n", name, v_hrze, v_hpmz, adv)
end

# Kill rate diagnostics for HPMZ
println("\n  HPMZ kill rates at peak (1/day):")
t_peak_hpmz = 0.25
C_peak_hpmz = hpmz_concs(t_peak_hpmz)
@printf("    %-15s  %10s  %10s  %10s  %10s\n",
        "Drug", "replicat.", "non-repl.", "intracell.", "persister")
println("    " * "-" ^ 65)
for (drug, C_p) in sort(collect(C_peak_hpmz), by=first)
    rates = [site_drug_kill(drug, sp, C_p, kill_params, lesion_params) for sp in subpops]
    @printf("    %-15s  %10.4f  %10.4f  %10.4f  %10.4f\n", drug, rates...)
end
totals_hpmz = [total_site_kill(C_peak_hpmz, sp, kill_params, lesion_params) for sp in subpops]
@printf("    %-15s  %10.4f  %10.4f  %10.4f  %10.4f\n", "TOTAL", totals_hpmz...)

println("\n  HRZE vs HPMZ total kill rates (1/day) at peak:")
@printf("    %-15s  %10s  %10s  %10s  %10s\n", "", "replicat.", "non-repl.", "intracell.", "persister")
@printf("    %-15s  %10.4f  %10.4f  %10.4f  %10.4f\n", "HRZE", totals...)
@printf("    %-15s  %10.4f  %10.4f  %10.4f  %10.4f\n", "HPMZ", totals_hpmz...)

# ============================================================================
# 15. HPMZ plots
# ============================================================================
println("\nGenerating HPMZ plots...")

B_r_hpmz  = [max(sol_hpmz.u[i][1], 1.0) for i in eachindex(sol_hpmz.u)]
B_nr_hpmz = [max(sol_hpmz.u[i][2], 1.0) for i in eachindex(sol_hpmz.u)]
B_i_hpmz  = [max(sol_hpmz.u[i][3], 1.0) for i in eachindex(sol_hpmz.u)]
B_p_hpmz  = [max(sol_hpmz.u[i][4], 1.0) for i in eachindex(sol_hpmz.u)]

p_hpmz = plot(xlabel="Time (days)", ylabel="CFU", title="HPMZ Bacterial Dynamics",
              yscale=:log10, legend=:topright, ylims=(1, 2e9))
plot!(p_hpmz, sol_hpmz.t, B_r_hpmz,  lw=2, label="B_r",  color=:red)
plot!(p_hpmz, sol_hpmz.t, B_nr_hpmz, lw=2, label="B_nr", color=:blue)
plot!(p_hpmz, sol_hpmz.t, B_i_hpmz,  lw=2, label="B_i",  color=:green)
plot!(p_hpmz, sol_hpmz.t, B_p_hpmz,  lw=2, label="B_p",  color=:purple)
vline!(p_hpmz, [HPMZ_TREATMENT_DAYS], ls=:dot, color=:orange, label="End HPMZ (wk 17)")
hline!(p_hpmz, [B_DETECT], ls=:dash, color=:red, label="Detection", alpha=0.5)

p_compare = plot(xlabel="Time (days)", ylabel="log10 B_total",
                 title="HRZE vs HPMZ Total Burden", legend=:topright)
plot!(p_compare, t_plot, log10.(B_tot_pl), lw=2, label="HRZE (6 mo)", color=:blue)
plot!(p_compare, sol_hpmz.t, log10.(B_r_hpmz .+ B_nr_hpmz .+ B_i_hpmz .+ B_p_hpmz),
      lw=2, label="HPMZ (4 mo)", color=:red)
vline!(p_compare, [HPMZ_TREATMENT_DAYS], ls=:dot, color=:red,    label="End HPMZ", alpha=0.7)
vline!(p_compare, [CONTINUATION_DAYS],   ls=:dot, color=:blue,   label="End HRZE", alpha=0.7)

p_bi_bp = plot(xlabel="Time (days)", ylabel="log10 CFU",
               title="B_i + B_p: Immune-Finishing Hypothesis", legend=:topright)
plot!(p_bi_bp, t_plot, log10.(B_i_pl .+ B_p_pl), lw=2, label="HRZE B_i+B_p", color=:blue)
plot!(p_bi_bp, sol_hpmz.t, log10.(B_i_hpmz .+ B_p_hpmz), lw=2, label="HPMZ B_i+B_p", color=:red)
vline!(p_bi_bp, [HPMZ_TREATMENT_DAYS], ls=:dot, color=:red, label="End HPMZ", alpha=0.7)

fig_g4 = plot(p_hpmz, p_compare, p_bi_bp, layout=(1, 3), size=(1800, 500), margin=5Plots.mm)
savefig(fig_g4, joinpath(ROOT, "results", "figures", "gate4_hpmz_prediction.png"))
println("Saved: results/figures/gate4_hpmz_prediction.png")

# Save HPMZ trajectory
traj_hpmz_df = DataFrame(
    time_days = sol_hpmz.t,
    B_r       = [sol_hpmz.u[i][1] for i in eachindex(sol_hpmz.u)],
    B_nr      = [sol_hpmz.u[i][2] for i in eachindex(sol_hpmz.u)],
    B_i       = [sol_hpmz.u[i][3] for i in eachindex(sol_hpmz.u)],
    B_p       = [sol_hpmz.u[i][4] for i in eachindex(sol_hpmz.u)],
    B_total   = [sum(sol_hpmz.u[i]) for i in eachindex(sol_hpmz.u)],
)
CSV.write(joinpath(ROOT, "results", "simulations", "bacterial_trajectory_hpmz.csv"), traj_hpmz_df)
println("Saved: results/simulations/bacterial_trajectory_hpmz.csv")

println("\n" * "=" ^ 60)
println("Script 02 complete. Gates 2, 3 (HRZE) and Gate 4 (HPMZ) evaluated.")
println("=" ^ 60)
