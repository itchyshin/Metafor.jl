# J3: exact QE.Wld for rma.glmm(measure = "OR", model = "CM.EL") on GL_tzero_cmel, in 256-bit arithmetic.
# The saturated model (random = FALSE) is a sum of independent Fisher noncentral hypergeometric log likelihoods, one per study,
# in theta_i = X.QE[i, ] * par. Its Hessian in theta is diag(I_i), I_i = Var_theta_i(X_i) (exact, analytic), so R's Schur-complement
# Wald statistic b2' (D - C A^-1 B) b2 equals sum_i I_i (theta_i - thetabar)^2 with thetabar = sum I_i theta_i / sum I_i (contrast
# identity; checked numerically below against the Schur form in R's own parametrisation). drop00 = TRUE removes study 1 (0/20 vs 0/20).
using Printf
setprecision(BigFloat, 256)
const T = [(3, 17, 6, 14), (0, 25, 2, 23), (8, 12, 11, 9), (5, 15, 9, 11), (2, 18, 0, 20)]   # after drop00, R's order
lc(n, k) = big(binomial(big(n), big(k)))
function moments(t, θ)
    a, b, c, d = t; m1 = a + b; m2 = c + d; n = a + c
    us = max(0, n - m2):min(n, m1)
    w = [lc(m1, u) * lc(m2, n - u) * exp(θ * u) for u in us]
    s = sum(w); μ = sum(w .* us) / s; v = sum(w .* (us .- μ) .^ 2) / s
    return μ, v
end
function mle(t)   # root of a - E_theta[X] (finite only when a is strictly inside the support)
    a, b, c, d = t; lo = max(0, a + c - (c + d)); hi = min(a + c, a + b)
    (a == lo || a == hi) && return a == lo ? big(-Inf) : big(Inf)
    θ = big(0.0)
    for _ in 1:200
        μ, v = moments(t, θ); δ = (a - μ) / v; θ += δ
        abs(δ) < big(10)^-70 && break
    end
    θ
end
wald(θs, Is) = (S = sum(Is); m = sum(Is .* θs) / S; sum(Is .* (θs .- m) .^ 2))
# (1) the limit value: exact MLE; studies 2 (0/25 vs 2/23) and 5 (2/20 vs 0/20) have theta-hat = -Inf / +Inf, and their terms
#     I_i (theta_i - thetabar)^2 -> 0 (I_i decays like exp(-|theta_i|)), so they drop out.
θhat = [mle(t) for t in T]
fin = findall(isfinite, θhat)
Ifin = [moments(T[i], θhat[i])[2] for i in fin]
QE_limit = wald(θhat[fin], Ifin)
# (2) the exact statistic at R's own end point of the saturated fit (theta_i from r-endpoints.R / r-xqe.R, all three settings give the same point)
θR = big.(parse.(Float64, ["-0x1.baf0cbfd6ebcp-1", "-0x1.815d376f2b7bfp+4", "-0x1.2e76e72df5ap-1", "-0x1.bffb6b88277cp-1", "0x1.7b8336491efc5p+4"]))
IR = [moments(T[i], θR[i])[2] for i in 1:5]
QE_Rpoint = wald(θR, IR)
# check of the contrast identity in R's parametrisation (intercept + 4 dummies, reference = last study as R's X.QE has it)
X = hcat(ones(Int, 5), [i == j ? 1 : 0 for i in 1:5, j in 1:4])
H = X' * (IR .* X)                                         # Hessian of -ll in (beta, gamma)
p = 1; A = H[1:p, 1:p]; B = H[1:p, p+1:end]; C = H[p+1:end, 1:p]; D = H[p+1:end, p+1:end]
par = X \ θR                                               # exact solve (X is square and invertible)
b2 = par[p+1:end]
QE_schur = (b2' * (D - C * inv(A) * B) * b2)
contrib = IR .* (θR .- sum(IR .* θR) / sum(IR)) .^ 2
# chi-square(4) upper tail, closed form for even df: exp(-x/2) (1 + x/2)
pchisq4(x) = exp(-x / 2) * (1 + x / 2)
println("theta-hat (exact MLE): ", join([@sprintf("%.17g", Float64(x)) for x in θhat], " "))
println("info at theta-hat (finite studies): ", join([@sprintf("%.17g", Float64(x)) for x in Ifin], " "))
@printf("QE.Wld exact, limit (MLE, boundary studies -> 0): %.17g   QEp.Wld (df 4): %.17g\n", Float64(QE_limit), Float64(pchisq4(QE_limit)))
@printf("QE.Wld exact at R's end point:                    %.17g   QEp.Wld (df 4): %.17g\n", Float64(QE_Rpoint), Float64(pchisq4(QE_Rpoint)))
@printf("  same via R's Schur form (beta, gamma):           %.17g   (|diff| %.2g)\n", Float64(QE_schur), Float64(abs(QE_schur - QE_Rpoint)))
println("  per-study terms at R's point: ", join([@sprintf("%.3g", Float64(x)) for x in contrib], " "))
@printf("  gap R end point vs exact MLE in finite theta: max %.3g\n", Float64(maximum(abs.(θR[fin] .- θhat[fin]))))
open("exact-tzero-qe.tsv", "w") do io
    println(io, "quantity\tvalue_17g")
    @printf(io, "QE.Wld_exact_limit\t%.17g\nQEp.Wld_exact_limit\t%.17g\nQE.Wld_exact_at_R_endpoint\t%.17g\nQEp.Wld_exact_at_R_endpoint\t%.17g\n",
            Float64(QE_limit), Float64(pchisq4(QE_limit)), Float64(QE_Rpoint), Float64(pchisq4(QE_Rpoint)))
end
