"""
Shape measures for survivorship and reproduction.
Based on Rage::shape_surv, shape_rep.
"""

"""
    shape_surv(lx::AbstractVector)

Shape of survivorship curve (Baudisch & Stott 2019 / `Rage::shape_surv`).
Ranges from `-0.5` (Type III, high early mortality) to `+0.5` (Type I, late mortality /
senescence), with `0.0` indicating constant mortality (Type II).

Computed as the area under the log-survivorship curve rescaled to ``[0, 1]`` on ``[0, 1]``
minus `0.5`:
``s = \\int_0^1 \\frac{\\log l(x) - \\log l(\\omega)}{\\log l(0) - \\log l(\\omega)}\\,dx - 0.5``.
"""
function shape_surv(lx::AbstractVector)
    # Keep positive survivorship values up to truncation
    lx_pos = Float64[float(v) for v in lx if v > 0]
    n = length(lx_pos)
    n < 2 && return 0.0

    log_lx = log.(lx_pos)
    span = log_lx[1] - log_lx[end]
    span ≈ 0.0 && return 0.0

    y = (log_lx .- log_lx[end]) ./ span
    x = range(0.0, 1.0; length = n)
    area = area_under_curve(collect(x), y)
    return area - 0.5
end

"""
    shape_rep(matU::AbstractMatrix, matR::AbstractMatrix;
              start::Int=1, xmax::Int=1000, lx_crit::Real=0.01)

Shape of reproduction curve (`Rage::shape_rep`).
Ranges from `-0.5` to `+0.5`.
Positive values indicate reproduction concentrated late in life;
negative values indicate early reproduction; `0` indicates constant reproduction.
"""
function shape_rep(
        matU::AbstractMatrix, matR::AbstractMatrix;
        start::Int = 1, xmax::Int = 1000, lx_crit::Real = 0.01
    )
    mx = mpm_to_mx(matU, matR; start = start, xmax = xmax, lx_crit = lx_crit)

    n = length(mx)
    n < 2 && return 0.0

    # Normalize to cumulative reproduction
    cum_mx = cumsum(mx)
    total = cum_mx[end]
    total ≈ 0 && return 0.0
    cum_mx ./= total

    x = range(0.0, 1.0; length = n)
    area = area_under_curve(collect(x), cum_mx)

    return 0.5 - area
end
